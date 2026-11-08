from pathlib import Path
import sys
import subprocess

import pytest

pd = pytest.importorskip("pandas")
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "experiments"))
import rescue_lineage_catalog as mod  # noqa: E402


def test_decimal_looking_identifiers_keep_distinct_alleles_and_years(tmp_path, monkeypatch):
    files = {
        "DEFAULT_PER_GENOME": "genome_id,model,status,arm,species,drug,half,y,rescue_contrib,mean_n_mut\n"
        "562.100,logreg,OK,family_era_matched,Ec,d,0,1,0.6,1\n"
        "562.1,logreg,OK,family_era_matched,Ec,d,0,0,-0.4,2\n",
        "DEFAULT_INVENTORY": "genome_id,call_kind,feature_eligible,gene_symbol,allele_name\n"
        "562.100,bla_protein,true,blaA,A\n562.1,bla_protein,true,blaB,B\n",
        "DEFAULT_ALLELE_LABELS": "allele,n_variants\nA,1\nB,2\n",
        "DEFAULT_LABELS": "genome_id,collection_year\n562.100,2010\n562.1,2020\n",
    }
    for name, content in files.items():
        path = tmp_path / (name + ".csv")
        path.write_text(content)
        monkeypatch.setattr(mod, name, path)
    inputs = mod.load_catalog_inputs()
    long, totals = mod.build_catalog(*inputs)
    assert list(zip(long.genome_id, long.allele, long.year_min)) == [
        ("562.100", "A", 2010), ("562.1", "B", 2020)]
    assert totals["family_era_matched"]["match"]
    inputs[0]["genome_id"] = inputs[0].genome_id.astype(float)
    with pytest.raises(ValueError, match="numeric coercion"):
        mod.build_catalog(*inputs)


def test_census_does_not_cartesian_duplicate_decimal_looking_genome_ids(tmp_path):
    shards = tmp_path / "shards"
    shards.mkdir()
    (shards / "shard_0.tsv").write_text(
        "genome_id\tfamily\tambler_num\tis_omega_loop\n573.2006\tSHV\t10\tfalse\n")
    (shards / "sha256sums.txt").write_text("fixture; actual inputs separately hashed\n")
    split = tmp_path / "split.csv"
    split.write_text("genome_id,split\n573.2006,test\n573.20060,test\n")
    out = tmp_path / "out"
    proc = subprocess.run([sys.executable, str(Path(mod.__file__).with_name("bla_denovo_census.py")),
                           "--shards", str(shards), "--split", str(split), "--out", str(out)],
                          capture_output=True, text=True)
    assert proc.returncode == 0, proc.stderr
    table = pd.read_csv(out / "novelty_census.csv").set_index("family")
    assert table.loc["SHV", "hold_rows"] == 1
    assert table.loc["SHV", "hold_genomes"] == 1
    assert "1 variant shard TSVs" in (out / "census_report.md").read_text()
