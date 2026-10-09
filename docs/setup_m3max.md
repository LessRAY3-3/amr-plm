# M3 Max 计算机环境（m3）

搭建日期：2026-10-10。本机（MacBook Pro M3 Max，64G 统一内存）承担所有
win4070（4070 8G 显存）吃不下的任务：ESMC-6B 量化、fullFT-600M、
Boltz-2 复合物结构+亲和力、ESM3 生成、SAE、数据工程。
所有操作经 `ssh m3` 远程执行，无交互、无 sudo。

## 机器配置

- macOS 27.0（Darwin 27.0.0，arm64），Apple Silicon M3 Max
- 统一内存 64G；磁盘 926G 总量 / 813G 空闲
- 用户 `leisirui`；**无 Homebrew**（mmseqs2 因此走 conda bioconda）
- SSH 免密、GitHub SSH 均已配好

## Miniforge

- 路径：`~/miniforge3`，conda **26.7.2**（2026-09-24 已预装，本次验证可用）
- 说明：按任务给定命令重新下载安装脚本时发现该目录已存在且 conda 完好，
  属重复安装，已中止下载，直接复用现有安装（`rm /tmp/mf.sh` 已执行）
- 环境：`amr`（Python **3.12.15**，conda-forge；pip **26.2.1** 为 `conda install pip` 补装——
  `conda create` 出来的环境初始不含 pip）
- 激活：`conda activate amr`，或直接用绝对路径 `~/miniforge3/envs/amr/bin/python`

### amr 环境核心包版本

| 包 | 版本 | 包 | 版本 |
|---|---|---|---|
| torch | 2.14.1（PyPI 默认轮，带 MPS） | transformers | 5.19.0 |
| peft | 0.21.2 | accelerate | 1.15.0 |
| xgboost | 3.4.1 | scikit-learn | 1.9.1 |
| pandas | 3.0.6 | numpy | 2.5.3 |
| matplotlib | 3.11.2 | scipy | 1.18.1 |
| biopython | 1.88 | h5py | 3.16.0 |
| pyyaml | 6.0.3 | requests | 2.34.2 |
| tqdm | 4.70.1 | ruff | 0.16.10 |
| pytest | 9.1.1 | huggingface_hub | 2.2.0 |
| mlx | 0.32.3 | boltz-community | 2.10.12 |
| rdkit | 2026.9.1 | pytorch-lightning | 2.6.6 |

## mmseqs2

无 Homebrew → bioconda 方案：

```bash
~/miniforge3/bin/conda install -n amr -c bioconda -c conda-forge mmseqs2 -y
```

- 版本：**18.8cc5c**（bioconda osx-arm64 build `h44b2af9_0`）

## Boltz-2（复合物结构 + 亲和力，MIT）

- 安装：`pip install boltz-community` → **2.10.12**（PyPI 包名 `boltz-community`，
  即 [Novel-Therapeutics/boltz-community](https://github.com/Novel-Therapeutics/boltz-community)
  的 MPS 分支，支持 `--accelerator mps`）
- 权重来源：公开非 gated 仓库 **`moritztng/boltz-2`**（Boltz-2 官方权重的逐字节镜像，MIT）。
  未触碰任何 gated 仓库（biohub/*、EvolutionaryScale/* 等，等用户 token）
- **网络注意**：m3 直连 `huggingface.co` 超时，必须走镜像：
  `HF_ENDPOINT=https://hf-mirror.com`
- 下载与放置（huggingface_hub，落到 boltz 默认 cache `~/.boltz/`）：

```bash
HF_ENDPOINT=https://hf-mirror.com ~/miniforge3/envs/amr/bin/python - <<EOF
from huggingface_hub import hf_hub_download
import os
for f in ["boltz2_conf.ckpt", "boltz2_aff.ckpt", "mols.tar"]:
    hf_hub_download("moritztng/boltz-2", f, local_dir=os.path.expanduser("~/.boltz"))
EOF
```

| 文件 | 大小（字节） | 说明 |
|---|---|---|
| `~/.boltz/boltz2_conf.ckpt` | 2,286,561,469 | 结构/置信度模型 |
| `~/.boltz/boltz2_aff.ckpt` | 2,062,139,170 | 亲和力模型 |
| `~/.boltz/mols.tar` → `mols/` | 1,855,662,080（解压后 1.8G / 45,227 个 pkl） | CCD 分子组件库 |

- macOS libomp 去重（torch 与 scikit-learn 各带一份 libomp，不修会 OMP Error #15）：

```bash
~/miniforge3/envs/amr/bin/boltz-fix-macos-libomp   # Repointed 18 binaries
```

- 用法（MPS）：

```bash
boltz predict input.yaml --accelerator mps --use_msa_server
```

  MSA 走 colabfold 公共服务器 `api.colabfold.com`（m3 可达，已验证）。
  不加 `--use_msa_server` 时必须在 YAML 里自带 `msa:` 文件，否则报
  `Missing MSA's in input`。

## BV-BRC p3 CLI

**跳过，阶段 3 直接用 HTTPS 数据 API。**
调研结论：官方 macOS 分发是 [BV-BRC-CLI GitHub Releases](https://github.com/BV-BRC/BV-BRC-CLI)
的 `BV-BRC-<release>.dmg`（图形化安装），无 pip/conda 无交互安装路径；
PyPI 上的 `bvbrc` 是第三方 Data API 的 Python 封装，不是 p3 CLI 本体。
不阻塞——数据获取本就走 HTTPS Data API。

## git

- 仓库：`~/amr-plm`（`git@github.com:LessRAY3-3/amr-plm.git`）
- 本地身份：`LessRAY3-3 <lessray@users.noreply.github.com>`

## Smoke 输出

### torch MPS

```
torch 2.14.1
mps_available True
mps_built True
matmul_on_mps_ok True
recommended_max 55662788608   # torch.mps.recommended_max_memory() ≈ 51.8 GiB
```

### mmseqs2

```
$ ~/miniforge3/envs/amr/bin/mmseqs version
18.8cc5c
```

### boltz 导入与 CLI

```
$ python -c "import boltz; print(boltz.__version__)"
2.10.12
$ boltz predict --help     # 正常输出，含 --accelerator [gpu|cpu|tpu|mps]
```

### 端到端预测（MPS，26aa 蛋白 + 阿司匹林，含 affinity）

输入 `/tmp/boltz_smoke/test.yaml`，命令：

```bash
boltz predict test.yaml --accelerator mps --use_msa_server \
  --out_dir /tmp/boltz_smoke/out --diffusion_samples 1 --recycling_steps 1 --seed 42
```

关键输出：

```
GPU available: True (mps), used: True
Number of failed examples: 0
Predicting ━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━ 1/1 0:00:13 (structure)
Predicting property: affinity
Number of failed examples: 0
Predicting ━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━ 1/1 0:00:10 (affinity)
```

产物：`predictions/test/test_model_0.cif`、`affinity_test.json`、
`confidence_test_model_0.json`（confidence_score 0.642，iptm 0.416）等；affinity：

```json
{"affinity_pred_value": 1.1947, "affinity_probability_binary": 0.3754, "binder_chain": "B"}
```

（小体系 + 单 seed + 1 diffusion sample，数值仅证明管线跑通，不代表真实结合。）

## Blocked / 注意事项

1. **BV-BRC p3 CLI 装不上**（无无交互路径）→ 按计划跳过，阶段 3 用 HTTPS Data API。
2. **huggingface.co 直连不通**（m3 上 curl 超时）→ 已绕过：一切 HF 下载走
   `HF_ENDPOINT=https://hf-mirror.com`。boltz 运行时不会再联网拉权重（cache 已满）；
   但若将来清掉 `~/.boltz` 重下，记得带该环境变量。
3. **gated 模型未下载**（biohub/*、EvolutionaryScale/* 等）→ 等用户 token。
4. miniforge 为复用 2026-09-24 的既有安装，未重装。

## AMRFinderPlus（NCBI 耐药基因/点突变检测）

安装日期：2026-10-10。**注意包名**：bioconda 上不存在 `amrfinder` 包
（`PackagesNotFoundInChannelsError`），正确包名是 **`ncbi-amrfinderplus`**
（提供 `amrfinder` 可执行文件）：

```bash
source ~/miniforge3/etc/profile.d/conda.sh
conda install -n amr -c bioconda -c conda-forge ncbi-amrfinderplus -y
```

- 软件版本：**4.2.7**（bioconda osx-arm64 `h3496714_0`），依赖带 BLAST **2.17.0+**
- 数据库更新：`amrfinder -u`（小写；任务描述中的 `-U` 即此）自动拉取
  `https://ftp.ncbi.nlm.nih.gov/pathogen/Antimicrobial_resistance/AMRFinderPlus/database/latest`，
  m3 直连 NCBI FTP **无需代理**，全程 48 秒
  - DB 版本：**2026-08-07.1**（`version.txt`；`database_format_version.txt` = 4.2.0）
  - 目录：`~/miniforge3/envs/amr/share/amrfinderplus/data/latest` → `2026-08-07.1/`
  - 以后升级：重跑 `amrfinder -u`

### Smoke：KPC-2 protein 模式

输入 `/tmp/t.fa`：UniProt **Q9F663**（KPC-2，293 aa）FASTA，header 改为 `>test_KPC2`。

```bash
amrfinder -p /tmp/t.fa
```

结果（命中行节选）：

```
Protein id  Element symbol  Type  Class      Subclass    Method   %Cov  %Id  HMM
test_KPC2   blaKPC-2        AMR   BETA-LACTAM CARBAPENEM ALLELEP  100   100  NF012141.1
```

→ protein 模式正确标出 **blaKPC-2**（ALLELEP，覆盖/一致 100%，最近参考 WP_004199234.1）。
`amrfinder -V` 输出 Software version 4.2.7；DB 版本见运行头部 `Database version: 2026-08-07.1`。
