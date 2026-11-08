"""BLDB (https://bldb.eu) scraper: TEM / CTX-M / KPC mutation tables + protein FASTA.

BLDB has no bulk export or API; every enzyme lives on a class page with links to
its mutant table (M-BLDB) and its protein FASTA (seq_prot/*.fasta). This script
walks those pages, caches every raw response under data/raw/bldb_cache/
(gitignored, resumable) and parses the mutant tables into
data/processed/bldb_mutations.csv plus bldb_scrape_report.md; both products get
a ``.sha256`` sidecar (sha256sum format) so every scrape leaves a digest trail.

Site facts verified 2026-10-10 (also recorded in the report):
  * robots.txt -> HTTP 404, no crawler directives; we still throttle (>=1.5 s).
  * HTTPS is broken server-side (TLS handshake reset on :443 from curl,
    openssl and requests) -> all requests go over plain http://bldb.eu.
  * M-BLDB table columns: Ambler class | Protein name | Mutations | PubMed ID |
    DOI | PDB structures | Hydrolytic profile. There is NO substrate/inhibitor,
    NO MIC and NO R/S phenotype column, and no per-row Ambler *numbering* field
    ("Ambler class" is the class, A/B/C/D). Those CSV columns are therefore left
    empty rather than invented; mutation strings are kept verbatim.

Usage:
    .venv/bin/python scripts/09_bldb_scrape.py                 # all 3 families
    .venv/bin/python scripts/09_bldb_scrape.py --limit 3       # smoke test
"""
import argparse
import csv
import hashlib
import html as html_mod
import re
import time
from collections import defaultdict
from pathlib import Path

import requests

BASE_DEFAULT = "http://bldb.eu"
FAMILIES_DEFAULT = ["TEM", "CTX-M", "KPC"]
DELAY_DEFAULT = 1.5  # seconds between request starts
MAX_RETRIES_DEFAULT = 3  # retries after the first attempt, exponential backoff
USER_AGENT = "AMR-pLM-BLDB-Scraper/1.0 (academic research; beta-lactamase mutation database)"

REPO_ROOT = Path(__file__).resolve().parent.parent
CACHE_DIR_DEFAULT = REPO_ROOT / "data" / "raw" / "bldb_cache"
CSV_DEFAULT = REPO_ROOT / "data" / "processed" / "bldb_mutations.csv"
REPORT_DEFAULT = REPO_ROOT / "data" / "processed" / "bldb_scrape_report.md"

AMBLER_CLASSES = {"A", "B1", "B2", "B3", "C", "D"}

# Class-page enzyme columns are resolved by <th> header name (fixed 0-based
# indices silently misread cells when BLDB reorders columns); names below are
# the header text normalised to [a-z0-9] only:
# Ambler class | Protein name | Alternative names | Subfamily | GenPeptID |
# GenBankID | PubMedID (DOI) | Sequence | #PDB structures | Mutants |
# Phenotype | Functional information | Natural/Acquired
CLASS_COLUMNS = {
    "amblerclass": "ambler_class",
    "proteinname": "name",
    "sequence": "fasta_url",
    "numberofpdbstructures": "pdb_url",
    "mutants": "mutants_url",
    "phenotype": "phenotype",
    "functionalinformation": "functional_info",
}

CSV_COLUMNS = [
    "family",
    "enzyme_name",
    "mutation",
    "ambler_numbering",
    "substrate_inhibitor",
    "phenotype_resistance",
    "mic",
    "pmid",
    "doi",
    "pdb_structures",
    "hydrolytic_profile_url",
    "enzyme_ambler_class",
    "enzyme_phenotype",
    "enzyme_functional_info",
    "source",
]


class FetchError(Exception):
    """Raised when a URL still fails after all retries."""


def decode_bytes(raw: bytes) -> str:
    try:
        return raw.decode("utf-8")
    except UnicodeDecodeError:
        return raw.decode("latin-1")


def cache_path_for(url: str, cache_dir: Path) -> Path:
    """Map a URL to a cache file, mirroring path + query (e.g. M-BLDB.php__prot=TEM-1).

    Fail-closed on any path that would land outside ``cache_dir``: links come
    from scraped HTML, so a ``../`` segment or an absolute path must never be
    able to write (or later read) a file elsewhere on disk.
    """
    rel = re.sub(r"^https?://[^/]+/", "", url)
    rel = rel.replace("?", "__").replace("&", "__")
    if not rel or rel.startswith("/") or ".." in Path(rel).parts:
        raise FetchError(f"unsafe cache path for {url!r}: {rel!r}")
    root = cache_dir.resolve()
    path = (root / rel).resolve()
    if root not in path.parents:
        raise FetchError(f"cache path escapes {root}: {url!r} -> {path}")
    return path


class PoliteFetcher:
    """Cache-first GET with a fixed gap between request starts and bounded backoff."""

    def __init__(self, cache_dir: Path, delay: float = DELAY_DEFAULT, max_retries: int = MAX_RETRIES_DEFAULT):
        self.cache_dir = cache_dir
        self.delay = delay
        self.max_retries = max_retries
        self.session = requests.Session()
        self.session.headers["User-Agent"] = USER_AGENT
        self._last_start = 0.0
        self.n_requests = 0
        self.n_cached = 0

    def get(self, url: str) -> str:
        path = cache_path_for(url, self.cache_dir)
        if path.exists() and path.stat().st_size > 0:
            self.n_cached += 1
            return decode_bytes(path.read_bytes())

        last_error = "unknown"
        for attempt in range(self.max_retries + 1):
            if attempt:
                time.sleep(2**attempt)  # 2s, 4s, 8s
            wait = self.delay - (time.monotonic() - self._last_start)
            if wait > 0:
                time.sleep(wait)
            self._last_start = time.monotonic()
            try:
                resp = self.session.get(url, timeout=30)
            except requests.RequestException as exc:
                last_error = f"{type(exc).__name__}: {exc}"
                continue
            if resp.status_code == 200:
                path.parent.mkdir(parents=True, exist_ok=True)
                path.write_bytes(resp.content)
                self.n_requests += 1
                return decode_bytes(resp.content)
            last_error = f"HTTP {resp.status_code}"
            if 400 <= resp.status_code < 500 and resp.status_code != 429:
                break  # client errors will not heal on retry
        raise FetchError(f"{url} -> {last_error}")


def cell_text(cell: str) -> str:
    """Visible text of one <td>/<th>: strip tags, unescape entities, collapse whitespace."""
    text = re.sub(r"<[^>]+>", " ", cell)
    return re.sub(r"\s+", " ", html_mod.unescape(text)).strip()


def first_href(cell: str) -> str:
    m = re.search(r'href="([^"]+)"', cell)
    return m.group(1) if m else ""


def parse_family_classes(enzymes_html: str) -> dict[str, str]:
    """Family -> Ambler class, from the Enzymes.php tree links (BLDB.php?prot=A#TEM)."""
    mapping: dict[str, str] = {}
    for cls, family in re.findall(r'(?:xlink:)?href="BLDB\.php\?prot=([A-Za-z0-9]+)#([^"]+)"', enzymes_html):
        mapping.setdefault(family, cls)
    return mapping


def split_row_cells(row_html: str) -> list[str]:
    return re.findall(r"<td[^>]*>(.*?)</td>", row_html, re.S | re.I)


def norm_header(name: str) -> str:
    """Header cell -> lookup key: lowercase, keep [a-z0-9] only (BLDB uses <br> in names)."""
    return re.sub(r"[^a-z0-9]+", "", name.lower())


def parse_class_page(page_html: str, families: list[str]) -> dict[str, list[dict]]:
    """Enzyme rows per family, using the <a name="FAMILY"> section anchors.

    Column positions come from the page <th> header row via CLASS_COLUMNS;
    a page whose headers no longer carry the expected names raises instead
    of silently reading the wrong cells.
    """
    headers = [norm_header(cell_text(h)) for h in
               re.findall(r"<th[^>]*>(.*?)</th>", page_html, re.S | re.I)]
    col: dict[str, int] = {}
    for name, field in CLASS_COLUMNS.items():
        if name not in headers:
            raise ValueError(f"class page missing expected column: {name!r} (headers {headers})")
        col[field] = headers.index(name)
    max_col = max(col.values())
    anchors = [(m.start(), m.group(1)) for m in re.finditer(r'<a name="([^"]+)"></a>', page_html)]
    wanted = set(families)
    out: dict[str, list[dict]] = {fam: [] for fam in families}
    for i, (pos, family) in enumerate(anchors):
        if family not in wanted:
            continue
        end = anchors[i + 1][0] if i + 1 < len(anchors) else len(page_html)
        for chunk in re.split(r"<tr[^>]*>", page_html[pos:end]):
            cells = split_row_cells(chunk)
            if len(cells) <= max_col:
                continue
            if cell_text(cells[col["ambler_class"]]) not in AMBLER_CLASSES:
                continue
            out[family].append(
                {
                    "ambler_class": cell_text(cells[col["ambler_class"]]),
                    "name": cell_text(cells[col["name"]]),
                    "fasta_url": first_href(cells[col["fasta_url"]]),
                    "pdb_url": first_href(cells[col["pdb_url"]]),
                    "mutants_url": first_href(cells[col["mutants_url"]]),
                    "n_mutants": cell_text(cells[col["mutants_url"]]),
                    "phenotype": cell_text(cells[col["phenotype"]]),
                    "functional_info": cell_text(cells[col["functional_info"]]),
                }
            )
    return out


def parse_mutant_page(page_html: str) -> tuple[list[dict], list[str]]:
    """Parse the M-BLDB table. Returns (rows, anomalies); raises ValueError if no table."""
    table = None
    for cand in re.findall(r"<table.*?</table>", page_html, re.S | re.I):
        if re.search(r"<th.*?Mutations", cand, re.S | re.I):
            table = cand
            break
    if table is None:
        raise ValueError("no M-BLDB table with a 'Mutations' header found")

    headers = [cell_text(h).lower() for h in re.findall(r"<th[^>]*>(.*?)</th>", table, re.S | re.I)]
    col = {name: i for i, name in enumerate(headers)}
    missing = [name for name in ["ambler class", "protein name", "mutations", "pubmed id", "doi"] if name not in col]
    if missing:
        raise ValueError(f"M-BLDB table missing expected columns: {missing}")

    rows: list[dict] = []
    anomalies: list[str] = []
    for row_html in re.findall(r"<tr[^>]*>(.*?)</tr>", table, re.S | re.I):
        cells = split_row_cells(row_html)
        if not cells:
            continue
        if len(cells) != len(headers):
            anomalies.append(f"row with {len(cells)} cells (expected {len(headers)}): {cell_text(cells[0])[:40]}")
            continue
        texts = [cell_text(c) for c in cells]
        if texts[col["protein name"]] == "protein name":
            continue  # repeated header row
        pmids = list(dict.fromkeys(m for c in cells for m in re.findall(r"pubmed/(\d+)", c)))
        pmid = ";".join(pmids) or (texts[col["pubmed id"]] if texts[col["pubmed id"]].isdigit() else "")
        dois = list(dict.fromkeys(m for c in cells for m in re.findall(r'dx\.doi\.org/([^"\']+)', c)))
        doi_text = texts[col["doi"]]
        doi = ";".join(dois) or (doi_text if doi_text.lower().startswith("10.") else "")
        rows.append(
            {
                "ambler_class": texts[col["ambler class"]],
                "protein_name": texts[col["protein name"]],
                "mutations": texts[col["mutations"]],
                "pmid": pmid,
                "doi": doi,
                "pdb_url": first_href(cells[col["pdb structures"]]) if "pdb structures" in col else "",
                "hydrolytic_url": first_href(cells[col["hydrolytic profile"]]) if "hydrolytic profile" in col else "",
            }
        )
    return rows, anomalies


def build_csv_rows(family: str, enzyme: dict, mut_rows: list[tuple[str, dict]], seen: set) -> tuple[list[dict], int]:
    """Map parsed M-BLDB rows onto one enzyme; dedup across overlapping mutant pages."""
    rows, n_dup = [], 0
    for page_url, mut in mut_rows:
        key = (enzyme["name"], mut["mutations"], mut["pmid"], mut["doi"], mut["pdb_url"])
        if key in seen:
            n_dup += 1
            continue
        seen.add(key)
        rows.append(
            {
                "family": family,
                "enzyme_name": enzyme["name"],
                "mutation": mut["mutations"],
                "ambler_numbering": "",  # no per-row numbering column on BLDB (see report)
                "substrate_inhibitor": "",  # no substrate column in M-BLDB
                "phenotype_resistance": "",  # no R/S or direction column in M-BLDB
                "mic": "",  # no MIC column in M-BLDB
                "pmid": mut["pmid"],
                "doi": mut["doi"],
                "pdb_structures": mut["pdb_url"] and f"{BASE_DEFAULT}/{mut['pdb_url']}",
                "hydrolytic_profile_url": mut["hydrolytic_url"] and f"{BASE_DEFAULT}/{mut['hydrolytic_url']}",
                "enzyme_ambler_class": enzyme["ambler_class"],
                "enzyme_phenotype": enzyme["phenotype"],
                "enzyme_functional_info": enzyme["functional_info"],
                "source": page_url,
            }
        )
    return rows, n_dup


def limited(items: list, limit: int | None) -> list:
    return items if limit is None else items[:limit]


def scrape(families: list[str], cache_dir: Path, delay: float, max_retries: int, limit: int | None):
    fetcher = PoliteFetcher(cache_dir, delay=delay, max_retries=max_retries)
    report: dict = {"families": {}, "failures": defaultdict(list), "notes": [], "site": {}}

    # 1) robots.txt (record the actual result, whatever it is)
    try:
        fetcher.get(f"{BASE_DEFAULT}/robots.txt")
        report["site"]["robots"] = "robots.txt present (cached; review its rules before wider crawling)"
    except FetchError as exc:
        report["site"]["robots"] = f"robots.txt unavailable ({exc}) - no crawler directives found"

    # 2) family -> Ambler class, then the class page(s)
    enzymes_html = fetcher.get(f"{BASE_DEFAULT}/Enzymes.php")
    family_class = parse_family_classes(enzymes_html)
    for fam in families:
        if fam not in family_class:
            report["failures"][fam].append(f"{fam}: family anchor not found in Enzymes.php")

    class_cache: dict[str, dict[str, list[dict]]] = {}
    for fam in families:
        cls = family_class.get(fam)
        if cls is None:
            report["families"][fam] = {"ambler_class": None, "enzymes": []}
            continue
        if cls not in class_cache:
            page = fetcher.get(f"{BASE_DEFAULT}/BLDB.php?prot={cls}")
            class_cache[cls] = parse_class_page(page, families)
        report["families"][fam] = {"ambler_class": cls, "enzymes": class_cache[cls].get(fam, [])}

    # 3) fetch protein FASTA for every enzyme that links one
    for fam in families:
        for i, enzyme in enumerate(report["families"][fam]["enzymes"]):
            if limit is not None and i >= limit:
                break
            if not enzyme["fasta_url"]:
                continue
            try:
                text = fetcher.get(f"{BASE_DEFAULT}/{enzyme['fasta_url']}")
                if not text.lstrip().startswith(">"):
                    raise FetchError("response is not FASTA")
                enzyme["fasta_ok"] = True
            except FetchError as exc:
                enzyme["fasta_ok"] = False
                report["failures"][fam].append(f"{enzyme['name']}: FASTA failed ({exc})")
        if limit is None:
            print(f"[{fam}] FASTA done ({fetcher.n_requests} requests so far)", flush=True)

    # 4) fetch + parse every unique mutant page, index rows by protein name
    mutant_urls: dict[str, str] = {}  # url -> first linking enzyme name
    for fam in families:
        for i, enzyme in enumerate(report["families"][fam]["enzymes"]):
            if limit is not None and i >= limit:
                break
            if enzyme["mutants_url"]:
                mutant_urls.setdefault(enzyme["mutants_url"], enzyme["name"])

    parsed_pages: dict[str, list[dict] | None] = {}
    for url in mutant_urls:
        full = f"{BASE_DEFAULT}/{url}"
        try:
            rows, anomalies = parse_mutant_page(fetcher.get(full))
            parsed_pages[url] = rows
            note = f"mutant page {url}: {len(rows)} rows"
            if anomalies:
                note += f" ({len(anomalies)} malformed rows: {'; '.join(anomalies[:3])})"
            report["notes"].append(note)
        except (FetchError, ValueError) as exc:
            parsed_pages[url] = None
            report["notes"].append(f"mutant page {url}: FAILED ({exc})")
            for fam in families:
                for i, enzyme in enumerate(report["families"][fam]["enzymes"]):
                    if limit is not None and i >= limit:
                        break
                    if enzyme["mutants_url"] == url:
                        report["failures"][fam].append(f"{enzyme['name']}: mutant page failed ({exc})")

    rows_by_protein: dict[str, list[tuple[str, dict]]] = defaultdict(list)
    for url, rows in parsed_pages.items():
        for row in rows or []:
            rows_by_protein[row["protein_name"]].append((f"{BASE_DEFAULT}/{url}", row))

    # 5) build CSV rows per family
    seen_keys: set = set()
    csv_rows: list[dict] = []
    family_names = {
        fam: {e["name"] for e in report["families"][fam]["enzymes"]} for fam in families
    }
    for fam in families:
        for i, enzyme in enumerate(report["families"][fam]["enzymes"]):
            if limit is not None and i >= limit:
                break
            rows, n_dup = build_csv_rows(fam, enzyme, rows_by_protein.get(enzyme["name"], []), seen_keys)
            csv_rows.extend(rows)
            if n_dup:
                report["notes"].append(f"{fam}/{enzyme['name']}: dropped {n_dup} duplicate mutant rows")

    all_names = set().union(*family_names.values()) if family_names else set()
    skipped = sorted(name for name in rows_by_protein if name not in all_names)
    if skipped:
        n_rows = sum(len(rows_by_protein[name]) for name in skipped)
        report["notes"].append(
            f"{n_rows} mutant rows for proteins outside the requested families were skipped: "
            + ", ".join(skipped)
        )
    report["site"]["mutant_rows_parsed"] = sum(len(r) for r in parsed_pages.values() if r)
    report["site"]["mutant_rows_skipped"] = sum(len(rows_by_protein[name]) for name in skipped)
    report["site"]["mutant_pages_parsed"] = sum(1 for r in parsed_pages.values() if r is not None)

    # 6) per-family stats
    for fam in families:
        enzymes = limited(report["families"][fam]["enzymes"], limit)
        report["families"][fam]["enzymes"] = enzymes
        failed_names = {f.split(":")[0] for f in report["failures"].get(fam, [])}
        fasta_linked = sum(1 for e in enzymes if e["fasta_url"])
        fasta_ok = sum(1 for e in enzymes if e.get("fasta_ok"))
        report["families"][fam]["stats"] = {
            "enzymes": len(enzymes),
            "fasta_linked": fasta_linked,
            "fasta_ok": fasta_ok,
            "fasta_missing_link": sum(1 for e in enzymes if not e["fasta_url"]),
            "fasta_failed": fasta_linked - fasta_ok,
            "mutant_pages_linked": len({e["mutants_url"] for e in enzymes if e["mutants_url"]}),
            "enzymes_with_mutations": sum(1 for e in enzymes if rows_by_protein.get(e["name"])),
            "csv_rows": sum(1 for r in csv_rows if r["family"] == fam),
            "parse_ok": sum(1 for e in enzymes if e["name"] not in failed_names),
            "failed": sorted({e["name"] for e in enzymes if e["name"] in failed_names}),
        }

    report["site"]["requests"] = fetcher.n_requests
    report["site"]["cache_hits"] = fetcher.n_cached
    report["csv_rows_total"] = len(csv_rows)
    return csv_rows, report, fetcher


def write_csv(path: Path, rows: list[dict]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as fh:
        writer = csv.DictWriter(fh, fieldnames=CSV_COLUMNS)
        writer.writeheader()
        writer.writerows(rows)


def sha256_of(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def write_sha256_sidecar(path: Path) -> Path:
    """Write ``<name>.sha256`` in ``sha256sum -c`` format: digest, two spaces, filename."""
    sidecar = path.with_name(path.name + ".sha256")
    sidecar.write_text(f"{sha256_of(path)}  {path.name}\n", encoding="utf-8")
    return sidecar


def write_report(path: Path, report: dict, csv_path: Path, families: list[str]) -> None:
    try:
        csv_display = str(csv_path.relative_to(REPO_ROOT))
    except ValueError:
        csv_display = str(csv_path)
    lines = [
        "# BLDB scrape report",
        "",
        f"- 抓取日期：{time.strftime('%Y-%m-%d')}（脚本 `scripts/09_bldb_scrape.py`）",
        f"- 站点：{BASE_DEFAULT}；家族：{', '.join(families)}",
        f"- 产出：`{csv_display}`（{report['csv_rows_total']} 行）；"
        "原始 HTML/FASTA 缓存于 `data/raw/bldb_cache/`（gitignored，断点续传重建）",
        f"- 请求：{report['site'].get('requests', 0)} 次实际 HTTP，"
        f"{report['site'].get('cache_hits', 0)} 次缓存命中",
        "",
        "## 站点结构实况（决定了 CSV 能有哪些列）",
        "",
        f"- robots.txt：{report['site'].get('robots', '')}",
        "- HTTPS：服务器 :443 TLS 握手被重置（curl / openssl / requests 均失败），"
        "全部请求走 `http://bldb.eu`。",
        '- 页面流：`Enzymes.php`（系统发生树，家族 → Ambler class 锚点）→ `BLDB.php?prot=A`'
        '（按 `<a name="TEM">` 分节的酶表，13 列）→ 每酶 `M-BLDB.php?prot=…`（突变表）'
        "+ `seq_prot/*.fasta`。",
        "- M-BLDB 表列名（实际）：`Ambler class | Protein name | Mutations | PubMed ID | DOI | "
        "PDB structures | Hydrolytic profile`。",
        "- **不存在的列（CSV 对应列一律留空，未编造）**：substrate/inhibitor、MIC、"
        "抗性变化（R/S/增减）定性、独立的 Ambler 编号列——表中 `Ambler class` 是 A/B/C/D 类别而非编号；"
        "突变位点数字只存在于 `mutation` 原文中，页面未显式声明编号方案。",
        "- `Hydrolytic profile` 列是酶级动力学（F-BLDB，按底物 kcat/Km）入口，不是突变级表型；"
        "本脚本只抓突变级数据，F-BLDB 未抓。",
        "- 酶级信息（`enzyme_phenotype` / `enzyme_functional_info`）取自类页表的 `Phenotype`"
        "（2b/2be/2br 等标记）与 `Functional information` 列。",
        "",
        "## 各家族统计",
        "",
        "| family | Ambler class | 酶数 | FASTA 链接 | FASTA 成功 | 无序列链接 | 有突变行的酶 "
        "| CSV 行 | 解析成功 | 解析失败 |",
        "|---|---|---|---|---|---|---|---|---|---|",
    ]
    for fam in families:
        s = report["families"].get(fam, {}).get("stats")
        if not s:
            lines.append(f"| {fam} | - | 0 | - | - | - | - | 0 | 0 | 家族未在 Enzymes.php 找到 |")
            continue
        lines.append(
            f"| {fam} | {report['families'][fam].get('ambler_class') or '?'} | {s['enzymes']} | "
            f"{s['fasta_linked']} | {s['fasta_ok']} | {s['fasta_missing_link']} | "
            f"{s['enzymes_with_mutations']} | {s['csv_rows']} | {s['parse_ok']} | {len(s['failed'])} |"
        )

    any_failure = any(report["failures"].get(fam) for fam in families)
    lines += [
        "",
        "- “解析成功” = 该酶被引用的资源（FASTA、突变页）抓取与解析均无失败；"
        "本身无任何链接的酶无事可做，计入成功。",
        f"- 交叉核对：共抓取 {report['site'].get('mutant_rows_parsed', 0)} 行突变数据"
        f"（{report['site'].get('mutant_pages_parsed', 0)} 个突变页），"
        f"归属三家族 {report['csv_rows_total']} 行，"
        f"非目标家族蛋白跳过 {report['site'].get('mutant_rows_skipped', 0)} 行"
        "（站点 2026-10-10 自报全库 168 个突变条目，其余属于非目标家族，本脚本不抓）。",
        "",
        "## 失败清单（酶名 — 原因）",
        "",
    ]
    if any_failure:
        for fam in families:
            for item in report["failures"].get(fam, []):
                lines.append(f"- **{fam}** · {item}")
    else:
        lines.append("无（所有被引用的资源均抓取/解析成功）。")

    if report["notes"]:
        lines += ["", "## 备注", ""]
        lines += [f"- {n}" for n in report["notes"]]

    lines += [
        "",
        "## 断点续传",
        "",
        "已缓存文件直接跳过；重跑同一命令即续传。删除 `data/raw/bldb_cache/` 可强制全量重抓。",
        "",
    ]
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text("\n".join(lines), encoding="utf-8")


def main() -> int:
    parser = argparse.ArgumentParser(description="Scrape BLDB mutation tables + FASTA for selected families")
    parser.add_argument("--families", nargs="+", default=FAMILIES_DEFAULT, help="e.g. TEM CTX-M KPC")
    parser.add_argument("--delay", type=float, default=DELAY_DEFAULT, help="min seconds between requests")
    parser.add_argument("--max-retries", type=int, default=MAX_RETRIES_DEFAULT, help="retries per request")
    parser.add_argument("--cache-dir", type=Path, default=CACHE_DIR_DEFAULT)
    parser.add_argument("--out", type=Path, default=CSV_DEFAULT, help="output CSV path")
    parser.add_argument("--report", type=Path, default=REPORT_DEFAULT, help="output report path")
    parser.add_argument("--limit", type=int, default=None, help="max enzymes per family (smoke tests)")
    args = parser.parse_args()

    t0 = time.time()
    csv_rows, report, fetcher = scrape(args.families, args.cache_dir, args.delay, args.max_retries, args.limit)
    write_csv(args.out, csv_rows)
    write_report(args.report, report, args.out, args.families)

    print(f"CSV -> {args.out} ({len(csv_rows)} rows)")
    print(f"csv sha256 -> {sha256_of(args.out)}")
    for out_path in (args.out, args.report):
        print(f"sidecar -> {write_sha256_sidecar(out_path)}")
    print(f"report -> {args.report}")
    for fam in args.families:
        s = report["families"].get(fam, {}).get("stats", {})
        print(
            f"  {fam}: enzymes={s.get('enzymes', 0)} parse_ok={s.get('parse_ok', 0)} "
            f"csv_rows={s.get('csv_rows', 0)} failed={len(s.get('failed', []))}"
        )
    print(f"requests={fetcher.n_requests} cache_hits={fetcher.n_cached} elapsed={time.time() - t0:.0f}s")
    return 0 if all(report["families"].get(f, {}).get("enzymes") for f in args.families) else 1


if __name__ == "__main__":
    raise SystemExit(main())
