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

1. **gated 模型未下载**（biohub/*、EvolutionaryScale/* 等）→ 按指示等用户 token，本次跳过。
2. **系统无 `curl`** → 已绕过：下载一律 `wget`（`rgi load --card_json <(curl ...)` 的
   原始写法不可用，且 CARD latest/data 是 tar.bz2，本来就需先解包）。
3. **conda 未 init 进 `.bashrc`** → 非阻塞；每条 ssh 命令前
   `source ~/miniforge3/etc/profile.d/conda.sh && conda activate amr`。
4. 无需 sudo 的步骤均顺利完成；无 blocked 项。
