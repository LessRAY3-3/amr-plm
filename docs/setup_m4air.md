# M4 Air 本机轻量环境（m4air）

搭建日期：2026-10-10。本机（MacBook Air M4）只做**编排 / 文档 / notebook / git 操作**，
不跑重负载（训练、嵌入、大规模聚类一律交 m3max / win4070，见 AGENTS.md 三机分工）。

## venv

- 路径：`/Users/lessray/Desktop/kimi code/amr-plm/.venv`（仓库根，已被 `.gitignore` 的 `.venv/` 排除，不入库）
- Python：Homebrew `/opt/homebrew/bin/python3.12`（3.12.14；系统自带 3.9.6 已 EOL，不用）
- 激活：`source .venv/bin/activate`，或直接用绝对路径 `.venv/bin/python`

## 依赖清单（直接安装的顶层包）

| 包 | 版本 | 用途 |
|---|---|---|
| jupyter | 1.1.1 | notebook / lab 元包 |
| ipykernel | 7.4.0 | kernel 注册 |
| pandas | 3.0.6 | 表格数据整理 |
| numpy | 2.5.3 | 数值计算 |
| matplotlib | 3.11.2 | 作图 |
| pyyaml | 6.0.3 | 配置读写 |
| requests | 2.34.2 | 数据/接口拉取 |
| tqdm | 4.70.1 | 进度条 |
| ruff | 0.16.10 | lint（line-length 100，select E4,E7,E9,F） |
| pytest | 9.1.1 | 测试（`testpaths=tests`，slow marker） |

完整锁定列表：`.venv/bin/pip freeze > requirements-m4air.txt`（按需生成，未入库）。

## Jupyter kernel

- 名称：`amr`
- kernelspec 位置：`/Users/lessray/Library/Jupyter/kernels/amr`
- 注册命令：`.venv/bin/python -m ipykernel install --user --name amr`
- 在 Jupyter 中选择 kernel **amr** 即可对应本 venv；或在 VS Code 中选
  `.venv/bin/python` 解释器。

## 用途说明

m4air 是编排中枢：SSH 调度另外两台机器、写 proposal/方法学文档、跑轻量
notebook（数据卡核对、结果汇总、画图）、执行 `ruff check` 与
`pytest -m "not slow"`、本仓库 git 操作。任何需要 GPU 或大内存的任务
不在本机执行。
