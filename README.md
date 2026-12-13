# sensitivity-supplement

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25146275.svg)](https://doi.org/10.5281/zenodo.25146275)

论文修订复现胶囊：SVZ / F3 / F5 各 Kaggle kernel 源码 + manifest（图表↔脚本↔
GEO accession↔kernel URL 映射）。

## 结构

```
kernels/            10 个 kernel 源码（与 Kaggle 上运行的版本逐字节一致）
manifest.md         完整映射表（脚本 ↔ kernel URL ↔ GEO ↔ 论文图表）
requirements.txt    复现环境（pin dualaxis v1.0.0 + pyaging 0.6.4 + numpy<2）
```

## 复现命令

每个 kernel 在 Kaggle 上公开可访问（自带运行证明：日志 + Output）。两种复现路径：

**路径 A（推荐，直接看运行证明）**：打开 manifest.md 中任一 kernel URL，
Output 标签页含完整执行日志（含 sanity 关卡与调试链）与全部产物文件。

**路径 B（本地重跑）**：

```bash
pip install -r requirements.txt

# Kaggle CLI 推送（需 kaggle.json API token）
# 1) 在 kaggle.com 新建 kernel（slug 见 manifest.md）
# 2) 将 kernels/<name>.py 内容粘入，或：
kaggle kernels init -p <workdir>
#   编辑 kernel-metadata.json：id=williamhlq/<slug>，enable_gpu=false
#   dataset_sources=["williamhlq/dualaxis-stage4-inputs"]（F3/SVZ 批次需要）
kaggle kernels push -p <workdir>
kaggle kernels status williamhlq/<slug>   # 轮询
kaggle kernels output  williamhlq/<slug> -p <outdir>
```

**注意**：
- `numpy==2.0.2` 必须先于 `pyaging==0.6.4` 安装（pyaging 与 numpy≥2.1 不兼容）；
- `f5_gse89275.py` 会自动 `pip install pyliftover` 并从 UCSC 下载 liftOver chain；
- 锁定协议判定规则见 `dualaxis` 包（`scan.py` / `stats.py`），kernel 内逻辑与其
  逐位一致——判据敏感性分析（SVZ 结局 3、F3 功效口径、F5 三态区分）的复现
  以包内 `register_delta`/`judge`/`run_scan` 为准。

## License

MIT — 见 LICENSE。
