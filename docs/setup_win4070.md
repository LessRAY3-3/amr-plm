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

1. ~~gated 模型未下载~~ **2026-10-10 实测已推翻**：biohub/*、EvolutionaryScale/* 当前匿名可访问（见下「蛋白模型公开组件 → 权重仓库门禁实测」），真·等 token 清单为空；ESMC-300M/600M 与 ESMFold2 权重**已于 2026-10-10 下齐**（见 HF 权重下载表），G0' 许可核验见 `licenses/` + `docs/methodology.md`。
2. **系统无 `curl`** → 已绕过：下载一律 `wget`（`rgi load --card_json <(curl ...)` 的
   原始写法不可用，且 CARD latest/data 是 tar.bz2，本来就需先解包）。
3. **conda 未 init 进 `.bashrc`** → 非阻塞；每条 ssh 命令前
   `source ~/miniforge3/etc/profile.d/conda.sh && conda activate amr`。
4. **ESMFold2 无法在本卡 GPU 推理**（2026-10-10 实测，见下 Smoke）：权重加载即
   OOM（峰值 7.281 GB / 7.62 GB），官方单卡参考在 H100 也要 ~19.7GB 显存 →
   结构预测任务按三机分工**移交 m3max**，本机只承担 ESMC 序列侧队列。
5. 无需 sudo 的步骤均顺利完成。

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
  2. esm 要求 transformers≥4.57.6,<5，实际 5.19.0（**保留**；esm/ProSST 实测加载均正常——
     **注意此「正常」仅指不报错**：5.x 下 ProSST 的 `cls.predictions.decoder.weight` 被
     **随机初始化**（checkpoint 缺该头），打分不可复现，见勘误
     `prosst_untied_head_2026-11-02` 与本文上方 ProSST 条目更正）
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
| biohub/ESMC-300M | 公开（匿名） | 1.3G | fullFT 对象；model.safetensors 1332MB（fp32，333.0M 参数）；下载 25.9s |
| biohub/ESMC-600M | 公开（匿名） | 2.2G | 4070 主干 / 冻结嵌入；model.safetensors 2300MB（fp32，575.0M 参数）；下载 93.0s |
| biohub/ESMFold2 | 公开（匿名） | 25G（逻辑 26.74GB） | 结构预测；6 个 safetensors 分片 26.3GB + ccd.pkl 417MB，**打包 ESMC-6B（6.58B 参数）**；下载 456.2s |

- 三仓 2026-10-10 经 `HF_ENDPOINT=https://hf-mirror.com HF_HUB_DISABLE_XET=1` +
  `snapshot_download` 匿名下齐（合计 ~30GB，ALL DONE 575.1s；中途 1 次 read timeout
  由 huggingface_hub 自动断点续传，无需干预）；**计划的"~10G 以内"被 ESMFold2
  单仓 26.74GB 推翻**——ESMFold2 内含 ESMC-6B 主干，不是小模型
- 许可：三仓均 MIT（见 `licenses/biohub-*.LICENSE` 与 `docs/methodology.md`
  License notes · G0' 实测）；ESM-2 650M 与 ProSST-2048 本次未重复下载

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
  （ProSSTForMaskedLM，117.2M 参数）；
  **本行原写「`cls.predictions.decoder.weight` 为 tied 权重的常规缺省」是误读，特此更正
  （勘误 `prosst_untied_head_2026-11-02`）**：该 checkpoint 275 张量里**没有**这个头、
  config 也无 `tie_word_embeddings`，而 vendor 代码 `_tied_weights_keys` 声明它本应 tied；
  transformers **5.x** 下 `from_pretrained` 会把它**随机初始化**（日志
  `MISSING ... newly initialized`），**每次加载一个新头** ⇒ 当时的打分不可复现。
  transformers **4.57.6** 才会在加载内应用声明的 tie。正确做法见
  `scripts/23_prosst_score.py`（显式 tie + fail-closed）与
  `results/prosst_untied_erratum/erratum.md` §2；tied 头 sha 恒为
  `42146fdf9793…`（= word-embedding 权重 sha）；
  完整零样本打分还需结构 token（Foldseek/DSSP），阶段 5 再接

### Smoke：biohub ESMC-600M / ESMC-300M @ RTX 4070（脚本 ~/smoke_esmc.py，TEM-1 264aa）

官方接口（`~/esm` README「Running ESMC Through Hugging Face」）：
`EsmcForMaskedLM.from_pretrained("<repo>", device="cuda", local_files_only=True)` + `EsmcTokenizer()`
（`esm.pretrained.ESMC_600M_202412()` 是同一路径的废弃包装，README 已标 deprecated）。
`local_files_only=True` + `HF_HUB_OFFLINE=1` 纯走本地缓存：

```
torch 2.14.1+cu126   device: NVIDIA GeForce RTX 4070 Laptop GPU   esm 3.4.1.post1
input_ids (1, 266) = TEM-1 264aa + cls/eos

biohub/ESMC-600M: 575.0M 参数   load 1.29s   forward(warm) 0.047s
  last_hidden_state (1, 266, 1152)   hidden_states 37 层   logits (1, 266, 64)
  finite True   std 0.0453
  peak_mem_allocated 2.314 GB（reserved 2.340 GB / 7.6 GB）
biohub/ESMC-300M: 333.0M 参数   load 0.94s   forward(warm) 0.029s
  last_hidden_state (1, 266, 960)    hidden_states 31 层   logits (1, 266, 64)
  finite True   std 0.0416
  peak_mem_allocated 1.314 GB（reserved 1.400 GB / 7.6 GB）
SMOKE OK
```

- 载入即打印三类 fallback 警告（transformer-engine / xformers+flash-attn / flash-attn RoPE
  缺失）→ 纯 PyTorch 路径，输出与融合核有 bf16 舍入级差异；阶段 5 若在意速度/数值再补核
- 两个模型均远低于 8G 显存上限，`LoRA-600M` / `fullFT-300M` 队列显存余量充足

### Smoke：biohub ESMFold2 @ RTX 4070 —— GPU 不可用，CPU 兜底通过（脚本 ~/smoke_esmfold2.py）

**Stage A：官方 README 写法直载 GPU**（`EsmFold2Model.from_pretrained(..., device="cuda",
esmc_precision="bf16")`）——**加载即 OOM，按指示记录不硬撑**：

```
gpu_total 7.62 GB   free_before 7.43 GB
torch.OutOfMemoryError: CUDA out of memory（挂在 model.to("cuda") 的权重搬运阶段）
peak_mem_allocated 7.281 GB（reserved 7.299 GB）   free_after 0.11 GB（本进程已占 7.44 GB）
```

- 权重 6.58B 参数 ×fp32 ≈ **26.3GB**（6 分片）；即便转 bf16 也要 ~13GB（其中 ESMC-6B
  ~12GB），8G 卡装不下。官方 cookbook 单卡参考（`esmfold2-none.py`，H100 80G、644aa）
  自己就报 **Max VRAM 19682 MB** → 本卡零余量
- Fold-CP 的 `wrap_model_with_cp(offload_esmc=True)` 也要先把 ESMC 放上 GPU 算一次性
  前向（~12GB 瞬时），单卡 8G 同样走不通 → **ESMFold2 结构预测移交 m3max（64G 统一内存）**，
  本机只留 ESMC 序列侧队列

**Stage B：CPU 兜底**（fp32 参考路径，`esmc_precision="fp32"`，降采样
num_loops=3 / num_sampling_steps=15，只为验证链路）：

```
load 7.8s（6.58B 参数，safetensors mmap；RSS 28.48 GB / mem_available 14.30 GB）
fold 430.6s（≈7.2 min；期间系统可用内存一度掉到 ~6 GB、swap 用掉 3 GB；跑完 RSS 27.14 GB）
plddt_n_res 264（= TEM-1 长度）   plddt_mean 0.9769   pTM 0.9937   ipTM 0.0000（单链无界面）
PDB ~/esmfold2_tem1_pred.pdb 存在，164,996 bytes，CA 原子 264 个
SMOKE OK
```

- **坑 1（dtype）**：整模 `dtype=torch.bfloat16` 装载会崩在 `atom_attention_encoder`
  的 `F.linear`——checkpoint 是 fp32，代码里有 fp32 中间量，撞上 bf16 权重报
  `expected m1 and m2 to have the same dtype, but got: float != c10::BFloat16`；
  CPU 路径必须全 fp32 才通
- **坑 2（内存）**：全 fp32 装载峰值 ~28.5GB，31G 内存机器**贴着上限**（swap 已动用）——
  CPU 折叠只是冒烟，不是可用水线；正式结构任务按分工去 m3max
- pLDDT 0.9769 是**降采样设置下的冒烟值**（官方档 num_loops=20 / num_sampling_steps=100），
  只证明输入→折叠→PDB 链路通，不作精度结论

### 权重仓库门禁实测（2026-10-10，hf-mirror 匿名 model_info + config.json 探针）

原计划把 biohub/*、EvolutionaryScale/* 一律当 gated 跳过，实测**已公开**（对照组
meta-llama/Llama-3-8B 正确返回 401，证明镜像的门禁信息可信）：

- 公开（gated=False，匿名可下）：biohub/ESMC-{300M,600M,6B}、biohub/esmc-{300,600}m-2024-12、
  biohub/esmc-6b-2024-12、biohub/ESMFold2、biohub/ESMFold2-Experimental、biohub/esm3-sm-open-v1、
  EvolutionaryScale/esm3-sm-open-v1
- 首次只取各 <10KB 的 config.json 做可达性探针；**2026-10-10 同日已把
  ESMC-300M / ESMC-600M / ESMFold2 三个权重全量下齐**（见上表），其余（ESMC-6B、
  esm3-sm-open-v1 等）仍只探针未下
- **真·等 token 清单：空**
