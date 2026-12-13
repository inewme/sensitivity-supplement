# sensitivity-supplement manifest

图表 ↔ 脚本 ↔ GEO accession ↔ Kaggle kernel 映射（论文修订胶囊）。
所有 kernel 公开可访问（自带运行证明：完整日志 + 输出文件）。
本胶囊与 axis2 主库（private）的锁定协议文档、results/ 落盘产物一一对应。

## SVZ 验证臂（论文：判据敏感性 §1.1 / 结局 3）

| 脚本 | Kaggle kernel | GEO / 数据源 | 论文对应 |
|---|---|---|---|
| `kernels/stage5_svz_scan.py` | https://www.kaggle.com/code/williamhlq/stage5-svz-scan | GSE224438（SVZ 靶向队列；计数 = 作者 Zenodo 处理对象） | SVZ 臂三重不可行（δ_noise>δ_bio、对照 LOO 超界、方向 sanity 反转）；OLG_Lin 方向注记 |

## F3 转录组干预扫描（论文：0/26 臂 + 功效口径）

| 脚本 | Kaggle kernel | GEO accession | 论文对应 |
|---|---|---|---|
| `kernels/f3_gse131754.py` | https://www.kaggle.com/code/williamhlq/f3-gse131754 | GSE131754 | 批次 A：8 干预 19 臂；CR/RAP 负向趋势但 δ*₈₀≈1300–1400 不可判定 |
| `kernels/f3_gse224378.py` | https://www.kaggle.com/code/williamhlq/f3-gse224378 | GSE224378（GSE224447 SuperSeries 肝 RNA 子系列） | 批次 B：异体共生 6 臂；LT σ0_A=1122 结构性不可判定 |
| `kernels/f3_gse132129.py` | https://www.kaggle.com/code/williamhlq/f3-gse132129 | GSE132129 | 批次 C：quercetin（senolytic 代理，证据降级）SKM 3v3；σ0_A=1429 κ=0.61 |

## F5 甲基化双钟（论文：三态区分 + 目标象限缺席）

| 脚本 | Kaggle kernel | GEO accession | 论文对应 |
|---|---|---|---|
| `kernels/f5_clockcheck.py` | https://www.kaggle.com/code/williamhlq/f5-clockcheck | —（pyaging 0.6.4 时钟可用性探针，零计算前置） | 方法学：坐标钟 petkovich/stubbs 存在性 + numpy<2 坑 |
| `kernels/f5_gse182991.py` | https://www.kaggle.com/code/williamhlq/f5-gse182991 | GSE182991 | D-1 HGPS：衰老钟贴实龄无超速；GA 钟产后饱和；诚实阴性 |
| `kernels/f5_gse54848.py` | https://www.kaggle.com/code/williamhlq/f5-gse54848 | GSE54848 | D-2 重编程：两钟同降 25/30（co-reset）；bohlin −8.44 周 / horvath −54.6 岁 定量 |
| `kernels/f5_gse89275.py` | https://www.kaggle.com/code/williamhlq/f5-gse89275 | GSE89275（SuperSeries；WGBS1/2 = GSE89273/GSE89274） | D-3 CR/RAP/dwarf：mm10→mm9 liftOver 三臂探针；stubbs 94.3% 覆盖；CR/dwarf < Old；petkovich 分歧如实记录 |
| `kernels/f5_gse224361.py` | https://www.kaggle.com/code/williamhlq/f5-gse224361 | GSE224361（GSE224447 DNAm 子系列，mammal40） | D-4 异体共生：mammalian1 双向年龄交换（OldHet −0.29 p=0.032 / YoungHet +0.18 p=0.008）复刻 Zhang 2023 |
| `kernels/f5_gse224352.py` | https://www.kaggle.com/code/williamhlq/f5-gse224352 | GSE224352 | D-5 妊娠纵向：原始 TP4 +0.229 (p=0.010) vs 日历校正后 +0.106 (p=0.17)；未复现声明 |

## 判定工具包

`dualaxis` v1.0.0（GitHub: https://github.com/inewme/dualaxis-package ，
concept DOI: `10.5281/zenodo.25146273`）——锁定协议参考实现；kernel 内评分/判定
逻辑与其逐位一致。本胶囊自身 concept DOI: `10.5281/zenodo.25146275`。

## 结果核验

axis2 主库为 private，不公开 results/ 原始产物；公开核验路径 = 各 kernel 页面
的 Output 标签页（完整日志含全部 sanity 关卡、调试链与版本演进）+ 本胶囊脚本。
