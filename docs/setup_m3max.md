# M3 Max 计算机环境（m3）

搭建日期：2026-10-10。本机（MacBook Pro M3 Max，64G 统一内存）承担所有
win4070（4070 8G 显存）吃不下的任务：ESMC-6B 量化、fullFT-600M、
Boltz-2 复合物结构+亲和力、ESMFold2 结构预测、ESM3 生成、SAE、数据工程。
所有操作经 `ssh m3` 远程执行，无交互、无 sudo。

## 机器配置

- macOS 27.0（Darwin 27.0.0，arm64），Apple Silicon M3 Max
- 统一内存 64G；磁盘 926G 总量 / 813G 空闲
- 用户 `leisirui`；**无 Homebrew**（mmseqs2 因此走 conda bioconda）
- SSH 免密、GitHub SSH 均已配好
- 2026-10-10 DHCP 地址从 `192.168.124.18` 变为 `192.168.124.24`，m4air 的
  `~/.ssh/config` 中 `Host m3` 已改指 mDNS 名 `leisiruideMacBook-Pro.local`（防再次漂移）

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

## ESMC 权重（biohub 公开仓）+ ESM 官方代码

下载日期：2026-10-10。**biohub 系已全部公开（无需 token）**，走镜像：

```bash
HF_ENDPOINT=https://hf-mirror.com HF_HUB_DISABLE_XET=1 \
  ~/miniforge3/envs/amr/bin/python - <<'EOF'
from huggingface_hub import snapshot_download
for repo in ["biohub/ESMC-6B", "biohub/ESMC-600M"]:
    print(snapshot_download(repo))
EOF
```

### ESM 官方代码（m3）

```bash
git clone --depth 1 https://github.com/Biohub/esm ~/esm   # commit 43b4548，esm 3.4.1.post1
~/miniforge3/envs/amr/bin/pip install -e ~/esm --no-deps
# --no-deps 后按 import 报错逐包补装（共 4 个）：
~/miniforge3/envs/amr/bin/pip install zstd biotite cloudpathlib brotli
```

- esm 3.4.1.post1 元数据声明 `torch>=2.11,<2.12`、`transformers>=4.57.6,<5.0`，
  与环境实际的 torch **2.14.1** / transformers **5.19.0** 冲突（pip 仅告警不拦），
  ESMC 加载+前向 smoke 通过（见下）。
- flash_attn / deepspeed 未装：CUDA-only，MPS 用不上（ESMC 默认 `attn_implementation="sdpa"`）。

### 权重表（HF 默认缓存 `~/.cache/huggingface/hub/`）

| repo | 文件构成 | 大小（字节） | snapshot | 下载耗时 |
|---|---|---|---|---|
| `biohub/ESMC-6B` | 15 文件 = 6×safetensors 分片 + config/tokenizer/README 等；**仓库存储为 fp32** | 25,408,281,233（23.66 GiB） | `af1602ba…09e4` | 19m09s（01:17–01:36） |
| `biohub/ESMC-600M` | 9 文件 = 单 safetensors（fp32）+ config/tokenizer/README 等 | 2,300,257,715（2.14 GiB） | `fcc9d36f…c968` | 4m48s（01:36–01:41） |

- **纠正"6B≈12G"的预估**：仓库里是 **fp32 权重 25.4G**；bf16 是加载时
  `dtype=torch.bfloat16` cast，上卡后 MPS 占用 ~12G。
- 下载中 `cas-bridge.xethub.hf.co` 多次 read timeout，huggingface_hub 断点续传自动兜底；
  `HF_HUB_DISABLE_XET=1` 已设。
- ESMC-300M 已在 win4070 下过（1.3G），m3 不重复下载。

### LICENSE 结论

两仓仓库文件清单内**均无独立 LICENSE 文件**；模型卡 `license: [mit, other]`，
`license_link` 指向 THIRD_PARTY_NOTICE.md（第三方依赖清单），官方 README L362
原文 "These models are available under the MIT license." → **MIT**。
按 `licenses/<owner>-<repo>.LICENSE` 约定入库存档：

- `licenses/biohub-ESMC-6B.LICENSE`（本次新建，卡片元数据+文件清单+MIT 全文 md5+第三方清单）
- `licenses/biohub-ESMC-600M.LICENSE`（win4070 G0' 已存，内容同源，未重复）

### Smoke（MPS，bf16，TEM-1 264 aa）

```bash
HF_ENDPOINT=https://hf-mirror.com ~/miniforge3/envs/amr/bin/python - <<'EOF'
import torch, time
from esm.models.esmc import EsmcForMaskedLM, EsmcTokenizer
t0=time.perf_counter()
model = EsmcForMaskedLM.from_pretrained("biohub/ESMC-6B", device="mps", dtype=torch.bfloat16).eval()
print("load", time.perf_counter()-t0)
enc = EsmcTokenizer()([TEM1_SEQ], return_tensors="pt")   # TEM1_SEQ 为 264aa TEM-1 序列
with torch.inference_mode():
    out = model(**{k: v.to("mps") for k, v in enc.items()}, output_hidden_states=True)
print(out.last_hidden_state.shape, out.hidden_states.shape)
EOF
```

| 模型 | load | forward cold / warm | MPS driver 峰值 | MPS alloc | 进程 RSS 峰值 | last_hidden | hidden_states |
|---|---|---|---|---|---|---|---|
| ESMC-6B | 14.3s | 0.84s / 0.39s | 13.01 GiB | 11.93 GiB | 33.42 GiB | (1, 266, 2560) | (81, 1, 266, 2560)（80 层+1） |
| ESMC-600M | 6.1s | 0.19s / 0.05s | 2.01 GiB | 1.07 GiB | 4.99 GiB | (1, 266, 1152) | (37, 1, 266, 1152)（36 层+1） |

- **bf16 在 MPS 一次通过，无需回退 fp32**；输出全 finite（6B hidden std 1.2536，600M std 0.0453）。
- 6B 进程 RSS 峰值 33.42 GiB = fp32 checkpoint 读入 + cast 所致（CPU 侧），
  MPS 侧仅 ~13 GiB，远低于 Metal 上限 51.8 GiB；logits 形状 (1, 266, 64)（33-token 词表）。

### mlx 量化版（可选调研）

**不存在**：`mlx-community` 名下无任何 ESMC 系模型——`author=mlx-community&search=esmc`
→ 0 结果；`mlx-community/ESMC-6B` / `-4bit` / `-8bit` / `ESMC-600M-4bit` 探测
（对照 fake id 亦 401、真实 id 200 的标定）均不存在；全站 `search=esmc` 前 100
命中无 mlx-community。→ 6B 直接用 torch/MPS bf16。

## ESMFold2 结构预测（biohub/ESMFold2，26.74GB）

下载日期：2026-10-10。win4070（8G）实测装不下 ESMFold2 → **结构预测正式移交本机**。
LICENSE 沿用 win4070 已存的 `licenses/biohub-ESMFold2.LICENSE`（同源），不重复入档。

### 权重下载

```bash
HF_ENDPOINT=https://hf-mirror.com HF_HUB_DISABLE_XET=1 \
  ~/miniforge3/envs/amr/bin/python -c \
  "from huggingface_hub import snapshot_download; print(snapshot_download('biohub/ESMFold2'))"
```

| 项 | 值 |
|---|---|
| 快照 | `69869f737beffec5294845ede23db5fc0b4f509e` |
| 文件 | 15 个 = 6×safetensors 分片（26,319,023,372 B，fp32，6.58B 参数含 ESMC-6B 主干）+ ccd.pkl（417,306,584 B）+ config/tokenizer/README 等 |
| 合计 | 26,736,928,754 B（26.74 GB，与 index `total_size` 核对一致） |
| 耗时 | **593.0s**（01:56–02:06；中途 cas-bridge 多次 read timeout，断点续传自动兜底，0 个残留 `.incomplete`） |

### Smoke（脚本 `~/smoke_esmfold2_m3.py`，MPS + bf16，官方 cookbook 档 num_loops=10 / num_sampling_steps=50）

| 序列 | len | load | fold | 进程 RSS 峰值 | MPS driver 峰值 | MPS alloc 峰值 | plddt_mean | pTM | ipTM | PDB |
|---|---|---|---|---|---|---|---|---|---|---|
| TEM-1 | 264 | 23.4s | **44.9s** | 33.54 GiB | 32.42 GiB | 24.59 GiB | **0.9786** | 0.9939 | 0.0000 | `~/esmfold2_tem1_pred.pdb`（164,996 B，CA 264） |
| KPC-2（Q9F663） | 293 | 23.6s | **46.3s** | 33.53 GiB | 32.42 GiB | 24.71 GiB | **0.9701** | 0.9484 | 0.0000 | `~/esmfold2_kpc2_pred.pdb`（177,551 B，CA 293） |

- **优先级链路 Stage 1（MPS+bf16）即通过**，未触发 MPS fp32 / CPU fp32 兜底。
- 对比：官方 cookbook H100 自报 Max VRAM 19,682 MB@644aa；win4070 CPU fp32
  冒烟 430.6s@264aa（降采样 3/15 档）→ 本机 MPS bf16 **44.9s 且官方档参数**，
  快 ~10×；pLDDT 0.9786 与 CPU 兜底 0.9769 同水平（264aa TEM-1）。
- pLDDT/pTM 为单序列无 MSA（`No MSA provided` warning）、单 seed=0、
  num_diffusion_samples=1 的冒烟值；正式跑分阶段 8 再定档。
- 内存余量：MPS driver 32.42 GiB / Metal 上限 51.8 GiB，RSS 33.5 / 64 GiB ——
  300 aa 级单链折叠余量充足。

### 推荐调用方式

`~/smoke_esmfold2_m3.py` 即参考实现（TEM-1/KPC-2 日志在
`logs/smoke_esmfold2_m3_{bf16,kpc2}_20261010.log`，logs/ 不入库）。核心三件套：

```python
import torch
from esm.models.esmfold2 import (
    ESMFold2InputBuilder, EsmFold2Model, ProteinInput, StructurePredictionInput,
)

model = EsmFold2Model.from_pretrained(
    "biohub/ESMFold2", device="mps", esmc_precision="bf16", local_files_only=True,
)
model.set_kernel_backend(None)   # fused/cueq 均 CUDA-only，默认 None 即可

spi = StructurePredictionInput(sequences=[ProteinInput(id="A", sequence=seq)])
with torch.inference_mode(), torch.autocast(device_type="mps", dtype=torch.bfloat16):
    result = ESMFold2InputBuilder().fold(
        model, spi, num_loops=10, num_sampling_steps=50,
        num_diffusion_samples=1, seed=0,
    )
# result.plddt / result.ptm / result.iptm
pc = result.complex.to_protein_complex().normalize_chain_ids_for_pdb()
pc.to_pdb(out_path)   # 注意 normalize_chain_ids_for_pdb() 返回新对象，不是原地改
```

### 坑（两个必补丁，均在 smoke 脚本内解决，未改 `~/esm` 源码）

1. **必须外层 `torch.autocast("mps", bf16)`**：官方 forward 里 autocast 的门是
   `use_amp = ref_pos.device.type == "cuda"`（model.py:1114），MPS 下永远不开；
   ESMC 是 bf16 而 trunk 是 fp32 → `LanguageModelShim.forward` 的
   `weights @ lm_z` 直接 `RuntimeError: Expected arguments of same type but got
   Float and BFloat16`（win4070 整模 bf16 崩 F.linear 是同族问题）。外层 autocast
   语义上等价于官方 CUDA 路径（fp32 权重 + bf16 autocast），一次修复。
2. **monkey-patch `torch.linalg.det` 升 fp32**：Kabsch 对齐
   （layers.py:1779 `det(U @ Vh)`）在 autocast 下收到 bf16 → MPS 上
   `linalg.lu_factor(): MPS doesn't support complex types`（实测 MPS det 对
   bf16/fp16 均崩、fp32 正常）。3×3 det 升 fp32 零精度影响。esmfold2 内仅此
   一个 det 调用点（svd 在 autocast 下自动保持 fp32，无需补）。
3. 小坑：`normalize_chain_ids_for_pdb()` **返回新 `ProteinComplex`**，必须接
   返回值；`esmc_precision` 仅作用于 ESMC 主干，trunk 恒为 checkpoint 的
   fp32（`dtype=None`），不要传 `dtype=torch.bfloat16` 整模 cast。
4. **m3 连不上 `rest.uniprot.org`**（DNS 解析失败，与 huggingface.co 超时不同）
   → 序列在 m4air 拉取后 scp 过去；HF 一律走 `HF_ENDPOINT=https://hf-mirror.com`。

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
3. ~~gated 模型未下载~~ → **biohub/* 已于 2026-10-10 全部公开**（无需 token），
   ESMC-6B/600M 已在 m3 下齐并 smoke（见「ESMC 权重」节）；EvolutionaryScale/* 等
   其余仓库本次未验证，仍按等 token 处理。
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
