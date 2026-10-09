# win4070 GPU 机器环境（win4070）

搭建日期：2026-10-10。RTX 4070 单卡机，承担 AGENTS.md 三机分工中的 GPU 串行队列
（LoRA-600M、fullFT-300M、嵌入提取、零样本校准、KPC 案例评测——单卡串行）。
所有操作经 `ssh win4070` 远程执行，无交互、无 sudo（本环境未遇到需要 sudo 的步骤）。

## 机器配置

- Ubuntu 24.04.5 LTS，x86_64，内核 7.0.0-38-generic
- 24 核 / 31G 内存 / 862G 磁盘空闲
- GPU：NVIDIA GeForce RTX 4070 Laptop GPU，8188 MiB
- 驱动 580.178.04（`nvidia-smi` 报 CUDA 13.0，向下兼容 cu126）
- 用户 `lessray`；SSH 免密、GitHub SSH（deploy key）均已配好
- 系统**无 `curl`**（`command not found`）→ 一律改用 `wget`

## Miniforge

- 官方脚本全新安装，路径 `~/miniforge3`，conda **26.7.2**，base Python 3.14.7
- 安装脚本未把 conda init 写入 `.bashrc`，**每次 ssh 会话需手动激活**：

```bash
source ~/miniforge3/etc/profile.d/conda.sh && conda activate amr
```

- 环境：`amr`（Python **3.12.15**，pip 26.2.1），体积约 8.6G（torch 占大头）
- 不激活时也可用绝对路径：`~/miniforge3/envs/amr/bin/python`、`.../bin/pip`

### amr 环境核心包版本

| 包 | 版本 | 包 | 版本 |
|---|---|---|---|
| torch | 2.14.1+**cu126** | transformers | 5.19.0 |
| peft | 0.21.2 | accelerate | 1.15.0 |
| xgboost | 3.4.1 | scikit-learn | 1.9.1 |
| pandas | 3.0.6 | numpy | 2.5.3 |
| matplotlib | 3.11.2 | scipy | 1.18.1 |
| biopython | 1.88 | h5py | 3.16.0 |
| pyyaml | 6.0.3 | requests | 2.34.2 |
| tqdm | 4.70.1 | ruff | 0.16.10 |
| pytest | 9.1.1 | huggingface_hub | 2.2.0 |

torch 安装命令（一次成功，**无需换 cu128**——cu126 轮子与驱动 580 验证可用）：

```bash
~/miniforge3/envs/amr/bin/pip install torch --index-url https://download.pytorch.org/whl/cu126
```

## mmseqs2

```bash
~/miniforge3/bin/conda install -n amr -c bioconda -c conda-forge mmseqs2 -y
```

- 版本：**18.8cc5c**（bioconda linux-64 build `hd6d6fdc_0`），一次解算成功

## RGI（CARD）

- 安装：`~/miniforge3/bin/conda install -n amr -c bioconda -c conda-forge rgi -y`
  → **RGI 6.0.8**，一次解算成功；自动带上了 blast **2.16.0+**、diamond **2.2.8**、
  prodigal **2.6.3**（均在 amr 环境内，`which blastp diamond prodigal` 已确认）

### CARD 数据库下载与加载

CARD `latest/data` 是 tar.bz2 包（系统无 curl，改 wget），解出 `card.json` 后加载：

```bash
mkdir -p ~/card_dl && cd ~/card_dl
wget -q -O card.tar.bz2 https://card.mcmaster.ca/latest/data   # 4.37 MB
tar -xjf card.tar.bz2                                          # card.json 38 MB

cd ~   # --local 模式把 localDB 建在当前目录，固定用 ~/localDB
source ~/miniforge3/etc/profile.d/conda.sh && conda activate amr
rgi load --card_json ~/card_dl/card.json --local
```

- 产物：`~/localDB/`（card.json + loaded_databases.json，37M）
- CARD 数据版本 **4.0.2**（`rgi database --local -v` → `4.0.2`）
- **用法注意**：`rgi main --local` 必须在 `~/`（localDB 所在目录）下运行

## git

- 仓库：`~/amr-plm`（`git@github.com:LessRAY3-3/amr-plm.git`，deploy key）
- 本地身份：`LessRAY3-3 <lessray@users.noreply.github.com>`

## Smoke 输出

### torch CUDA（RTX 4070）

```
torch: 2.14.1+cu126
cuda_available: True
cuda_version: 12.6
device: NVIDIA GeForce RTX 4070 Laptop GPU
total_mem_GB: 8.18
matmul_ok: True            # 2000x2000 GPU matmul + sum
```

（cu126 轮子 + 驱动 580.178.04 直接可用，未动用 cu128 备选。）

### mmseqs2 / RGI

```
$ mmseqs version
18.8cc5c
$ rgi main --version
6.0.8
$ rgi database --local -v
4.0.2
$ rgi main --local --help        # 正常输出，Resistance Gene Identifier - 6.0.8 - Main
```

## Blocked / 注意事项

1. ~~gated 模型未下载~~ **2026-10-10 实测已推翻**：biohub/*、EvolutionaryScale/* 当前匿名可访问（见下「蛋白模型公开组件 → 权重仓库门禁实测」），真·等 token 清单为空；本次仍按原指示未下 ESMC/ESMFold2 权重，阶段 5 需要时可直接 snapshot_download。
2. **系统无 `curl`** → 已绕过：下载一律 `wget`（`rgi load --card_json <(curl ...)` 的
   原始写法不可用，且 CARD latest/data 是 tar.bz2，本来就需先解包）。
3. **conda 未 init 进 `.bashrc`** → 非阻塞；每条 ssh 命令前
   `source ~/miniforge3/etc/profile.d/conda.sh && conda activate amr`。
4. 无需 sudo 的步骤均顺利完成；无 blocked 项。

## 蛋白模型公开组件（ESM 官方代码 + 公开权重，2026-10-10 增补）

### ESM 官方代码（github.com/Biohub/esm，ESMC / ESMFold2）

```bash
git clone --depth 1 https://github.com/Biohub/esm ~/esm     # HEAD 43b4548 = esm 3.4.1.post1
~/miniforge3/envs/amr/bin/pip install -e ~/esm --no-deps    # 见下方依赖冲突，故意不全量解算
~/miniforge3/envs/amr/bin/pip install einops "biotite>=1.0.0" rdkit msgpack-numpy \
  attrs cloudpathlib httpx tenacity zstd ipython ipywidgets py3dmol pydssp boto3 \
  pygtrie dna_features_viewer                              # esm 的其余依赖（缺啥补啥）
```

- 要求 Python ≥3.12（amr 3.12.15 满足）；`import esm` / `esm.pretrained` / `esm.models.esmc` 均正常
  （打印 transformer-engine / xformers / flash-attn 缺失时的纯 PyTorch fallback 警告——可选加速内核，
  不影响正确性）
- **依赖冲突（按指示记录，未强行解算）**：直接 `pip install -e .` 的解算结果是把 torch 降到 2.11.0
  并拖入 ~20 个 CUDA-13 轮子（nvidia-*-cu13、cuda-toolkit-13 等）、transformers 降到 <5——会破坏已验证的
  cu126 环境，故改用 `--no-deps` + 手动补装。`pip check` 现存 4 条违规：
  1. esm 要求 torch≥2.11,<2.12，实际 2.14.1+cu126（**保留，不降级**）
  2. esm 要求 transformers≥4.57.6,<5，实际 5.19.0（**保留**；esm/ProSST 实测加载均正常）
  3. esm 要求 cuequivariance-torch（未装）
  4. esm 要求 cuequivariance-ops-torch-cu13（未装）
  - 3/4 是 ESMFold2 可选 GPU kernel 后端（`set_kernel_backend("cuequivariance")`）；cu13 轮子与
    cu126 torch 存在匹配风险且会拉整套 cuda-toolkit-13 → 阶段 5 跑 ESMFold2 时再评估
- `esm.pretrained` 只提供 ESM3/ESMC 加载器，**没有 esm2 接口**——ESM-2 走 transformers（见下）

### HF 权重下载（镜像 hf-mirror → ~/.cache/huggingface/hub）

统一姿势：`HF_ENDPOINT=https://hf-mirror.com HF_HUB_DISABLE_XET=1` + huggingface_hub 2.2.0
`snapshot_download`（镜像速度 ~50MB/s+，全程无 token）。

| 仓库 | 门禁 | 缓存大小 | 说明 |
|---|---|---|---|
| facebook/esm2_t33_650M_UR50D | 公开 | 4.9G | 对照模型；排除 tf_model.h5（省 2.5G）；含 safetensors + pytorch_model.bin 双格式各 2.5G |
| AI4Protein/ProSST-2048 | 公开 | 448M | 零样本单模型 0.507 权重；model.safetensors 447M + 自带 modeling_prosst.py（trust_remote_code） |

- ProSST 正确仓库是 **AI4Protein/ProSST-2048**（官方 README 基准命令即用它），**不是 WestlakeNLP/***
  （该组织下无此模型）；AI4Protein 名下 ProSST 系共 15 个公开仓库（ProSST-20/128/512/1024/4096、
  ProSSTX-2048{,-1,-2}、Foldseek/DSSP/NO_* 结构 tokenizer 变体），本次只下 2048
- **GEMME：只查未装**。无官方 GitHub 主仓（第三方辅助脚本 GianLMB/gemme-utils）；官网
  www.lcqb.upmc.fr/GEMME 从本机网络连接超时（curl 000）；方法本体需要 jackhmmer + UniRef100
  MSA（或自带 MSA 文件）→ 依赖本地 MSA 管线，阶段 5 再定；本机已有 mmseqs2 18.8cc5c 可作 MSA 备选

### Smoke：ESM-2 650M @ RTX 4070（脚本 ~/smoke_esm2.py，TEM-1 263aa）

```
device: NVIDIA GeForce RTX 4070 Laptop GPU   torch: 2.14.1+cu126
load: 7.7s（651.0M 参数）   forward: 0.20s
input_ids (1, 266) → last_hidden_state (1, 266, 1280)，pooler_output (1, 1280)
finite: True   std: 0.2705
peak_mem_allocated: 2.524 GB（reserved 2.598 GB / 8.0 GB）
HF_HUB_OFFLINE=1 离线 load+forward 亦通过
SMOKE OK
```

- 加载报告：`lm_head.*` UNEXPECTED（MLM 头，用 EsmModel 时正常）、`pooler.*` MISSING（随机初始化）
  → 取表征用 `last_hidden_state`，不要用 `pooler_output`
- 附带验证 ProSST-2048：`AutoModelForMaskedLM + trust_remote_code` 在 transformers 5.19 下可加载
  （ProSSTForMaskedLM，117.2M 参数；`cls.predictions.decoder.weight` 为 tied 权重的常规缺省）；
  完整零样本打分还需结构 token（Foldseek/DSSP），阶段 5 再接

### 权重仓库门禁实测（2026-10-10，hf-mirror 匿名 model_info + config.json 探针）

原计划把 biohub/*、EvolutionaryScale/* 一律当 gated 跳过，实测**已公开**（对照组
meta-llama/Llama-3-8B 正确返回 401，证明镜像的门禁信息可信）：

- 公开（gated=False，匿名可下）：biohub/ESMC-{300M,600M,6B}、biohub/esmc-{300,600}m-2024-12、
  biohub/esmc-6b-2024-12、biohub/ESMFold2、biohub/ESMFold2-Experimental、biohub/esm3-sm-open-v1、
  EvolutionaryScale/esm3-sm-open-v1
- 本次只取各 <10KB 的 config.json 做可达性探针，**未下权重**（不在本次清单）
- **真·等 token 清单：空**
