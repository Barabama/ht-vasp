# SQS 受控重算：BCC-Al-Nb（Vegard 起点 + 固定 k 网格 + ISIF=3 vs 8）
> 本文是**证据/参考**文档，不是入口。当前状态与下一步见 [`SQS-工作线总览-20261107.md`](SQS-工作线总览-20261107.md)；审查结论见 [`SQS-审查记录-20261107.md`](SQS-审查记录-20261107.md)。


> 状态：**实验完成**（2026-11-02 00:15，14/14）；v2 作业 58034–58047（429e）；v1（EDIFFG=-0.02）已取消归档
>
> 归属：`ht-vasp` SQS-mix 数据产出/审查；不修改任何既有生产 batch
>
> 触发文档：`docs/archive-sqs-mix/TB2J与SQS数据审计-20261025.md`、`docs/archive-sqs-mix/ISIF8方案-科学审查-20261027.md`

## 1. 为什么重算

2026-10-25 审计与 2026-10-27 ISIF 审查确认，归档的 `*-sqs.json` 不能直接进 TDB：

1. **起点几何错误**：模板 a=2.8597 Å（mp-1487 B2-AlNi），比弛豫终态体积密 41–54%；
2. **两阶段不是同一能量面**：relax ENCUT=400、static ENCUT=520，x0.5 静态残余力非零；
3. **k 网格逐点不同**：`automatic_density` 按胞长生成（Γ 3×3×3 / 3×3×4 / 3×4×4）；
4. **电子设置与 DFPT-QHA 不一致**：`LREAL=Auto→T`、`ISYM=0`、`LASPH=True`、`ENAUG=1360`；
5. **每成分单实现**：Al-Nb 两次独立实现 x=0.5 差 32 meV/atom；
6. **无 ISIF 对照**：形状弛豫（ISIF=3）是否把随机相拉成三斜，未做受控判断。

## 2. 本次配方（`sqs-controlled-v1`）

| 项 | 取值 |
|---|---|
| 体系 | BCC-Al-Nb（二阶二元，9 模板池内） |
| 起点 | Vegard：`vpa(x)=x·16.1160+(1-x)·18.2581` Å³/atom（Al BCC 多形体 mp-998860；Nb BCC mp-75） |
| 超胞 | 2×2×2 → 16 站点 |
| Relax | `ENCUT=520`、`PREC=Accurate`、`ISYM=2`、`LREAL=False`、`LASPH=True`、`LMAXMIX=4`、`EDIFF=1e-6`、`EDIFFG=-0.05`、`NSW=200`、`ISPIN=2`、`MAGMOM={Al:0,Nb:0}` |
| ISIF | **3** 与 **8** 从同一结构出发（3=离子+形状+体积；8=离子+各向同性体积、形状锁定） |
| k 网格 | 固定 `4 4 4` Monkhorst-Pack（超胞），等价常规 2 原子胞 `8 8 8` 的采样密度；两点与端点共用 |
| Static | `NSW=0`、`IBRION=-1`、`ISTART=0`、`ICHARG=2`、`ALGO=Normal`、`NELM=200`，其余同 relax |
| 实现数 | 每成分 **2** 个独立 SQS 实现（sqsgenerator 0.5.6 不接受 seed 键，故为独立调用；记录 checksum） |

**为什么是 4×4×4 而不是 8×8×8**：超胞倒格矢是常规胞的一半，4×4×4（超胞）与 8×8×8（常规胞）在倒空间采样密度相同。审计文中「8×8×8」若按超胞理解会密 8 倍；本实验选择与 DFPT-QHA 层一致的采样。

## 3. 任务与作业

14 个任务：2 个纯元素端点 + 3 成分 × 2 实现 × 2 ISIF = 12 个 SQS 点。

| 任务 | Slurm |
|---|---|
| `ep-Al` | 58034 |
| `ep-Nb` | 58035 |
| `pt-x0.25-r0-isif3` / `isif8` | 58036 / 58037 |
| `pt-x0.25-r1-isif3` / `isif8` | 58038 / 58039 |
| `pt-x0.50-r0-isif3` / `isif8` | 58040 / 58041 |
| `pt-x0.50-r1-isif3` / `isif8` | 58042 / 58043 |
| `pt-x0.75-r0-isif3` / `isif8` | 58044 / 58045 |
| `pt-x0.75-r1-isif3` / `isif8` | 58046 / 58047 |

资源：`partCPU`、**`--nodelist=429e`**、`ntasks=16`、`48G`、`48:00:00`。429e 48 核，同时 3 个作业。

## 4. 目录与命令

```text
data/sqs_mixing/BCC-Al-Nb-v3-controlled/
├── tasks.json              # 任务清单、配方、结构 checksum
├── structures/*.vasp       # Vegard 起点 + SQS 结构
├── runs/<task_id>/         # jobflow store
├── results/<task_id>.json  # Static observation
├── logs/<task_id>.log
├── slurm_submissions.json
└── comparison.json         # --collect 产出
```

```bash
python scripts/sqs_controlled_rerun.py --status
python scripts/sqs_controlled_rerun.py --collect
```

## 5. 验收标准（collect 后判定）

1. **同构型 ISIF 对照**：对每个 (x, realization)，比较 ISIF=3 与 8 的 Hmix；
   若差 ≪ 实现间散差，形状弛豫不是主因；若同量级，则形状是决策项。
2. **实现散差**：每成分 2 实现的 Hmix 差，作为该成分的可达精度地板。
   预期远小于旧数据的 32 meV/atom（旧散差含起点/网格差异）。
3. **端点一致性**：Al/Nb 端点静态能量与 DFPT-QHA 的 `E0/atom` 差应显著小于旧数据的
   +13.7 / −17.4 meV/atom（旧差主要来自 LREAL/k 网格/ENAUG）。
4. **残余力**：ISIF=3/8 末态在 static 网格上的 max|F| 应 ≤ ~0.02 eV/Å；
   若 ISIF=8 因体积未弛豫而残留压力，需单独记录。
5. **不允许**：把任一结果直接写成生产 `*-sqs.json`；本实验只产出 `comparison.json`。

## 5bis. v1 → v2 变更（同日内）

v1（EDIFFG=-0.02, NSW=100）运行约 1 h 后，x=0.5 ISIF=3 的 4×4×4/520 eV 能量面在 max|F|≈0.18–0.28 eV/Å 处振荡，`EDIFFG=-0.02` 在预算内无法达到。为保证 ISIF=3 与 8 在同一力阈值下公平比较且都能收敛，**v2 统一改为 `EDIFFG=-0.05`、`NSW=200`**（沿用生产容差），端点一并重算以保持 Hmix 基准一致。v1 的全部产物已归档到 `data/sqs_mixing/BCC-Al-Nb-v3-controlled-ediiffg002/`，未覆盖。

## 5ter. 已观察到的第一个事实：x=0.25 / 0.75 的两个「实现」是同构的

用 `StructureMatcher(scale=False, attempt_supercell=False)` 比较两套 SQS 起点：

| 成分 | r0 vs r1 同构 | sqsgenerator objective |
|---|---|---|
| x=0.25 | **是**（Pma2） | 5/9 = 0.5556 |
| x=0.50 | 否（P1） | 11/48 = 0.2292 |
| x=0.75 | **是**（Cmmm） | 5/9 = 0.5556 |

即 16 站点、4/12 与 12/4 的成分上，SQS 最优解在对称意义下唯一，多次调用只换描述方式。
**「每成分 2 个独立实现」对 x=0.25/0.75 不成立**；只有 x=0.5 提供真实实现散差。
这与 `docs/archive-sqs-mix/SQS选点与参数依据-溯源-20261027.md` §4.2 用 x=0.5 的实现差估 σ 一致，
但也意味着 **x=0.25/0.75 的统计误差无法从本实验得到**——要估就必须换超胞尺寸
（更大的 SQS 空间）或换目标函数权重，不能靠重跑。

## 5quater. 第一个 ISIF 对照点（x=0.25，2 个实现实为同构）

| 任务 | 终态 V/atom | a/b | 空间群 | Hmix (meV/atom) |
|---|---:|---:|---|---:|
| `pt-x0.25-r0-isif3` | 17.612 | **1.1177** | Pma2 | **−129.11** |
| `pt-x0.25-r0-isif8` | 17.637 | **1.0000** | Pma2 | **−115.58** |
| `pt-x0.25-r1-isif8` | 17.637 | 1.0000 | Pma2 | −115.58（同一构型） |

参考能量（v2 端点）：Al **−3.653166**、Nb **−10.215556** eV/atom。

两点观察：

1. **ISIF=3 确实把立方胞拉成 a/b=1.118**（体积只差 0.14%），代价是 Hmix 比
   形状锁定的 ISIF=8 更负 **13.5 meV/atom**。这个量级与实现散差、与旧数据 32 meV/atom
   的实现差同量级 —— 说明 **形状自由度不是可以忽略的小项**，ISIF 选择是物理决策，
   不是数值噪声清理。
2. ISIF=8 在 x=0.25 上重现到 1e-6 eV/atom（两次实现同构），所以该点上的对照是
   干净的单变量比较。两实现的 Hmix 差：ISIF=3 **0.0035 meV**、ISIF=8 **0.0001 meV**
   —— 因为它们是同一个构型，这个「散差」只反映数值噪声，**不是实现散差**。

## 5quinquies. x=0.50 的弛豫行为（观察中，2026-11-01 21:30）

x=0.50 的三个运行在 `EDIFFG=-0.05` 下仍未收敛，力轨迹振荡而非单调下降：

| 任务 | 已走离子步 | max\|F\| 轨迹（末 8 步） |
|---|---:|---|
| `pt-x0.50-r0-isif3` | 11 | 0.34 → 0.39 → 0.54 → 0.93 → 0.79 → 0.72 → 0.50 → **0.43** |
| `pt-x0.50-r1-isif3` | 7 | 0.28 → 0.26 → 0.32 → 0.31 → 0.29 → 0.51 → **0.34** |
| `pt-x0.50-r0-isif8` | 10 | 0.32 → 0.29 → 0.23 → 0.18 → 0.14 → 0.14 → 0.16 → **0.14** |

两点：

- **ISIF=8（形状锁定）反而更稳**，力在 10 步内降到 0.14 并趋于平台；
  ISIF=3 在 11 步仍在 0.43 且往返。若只用 ISIF=3，这个成分在当前预算内可能需要
  150+ 离子步。
- 旧归档的 x=0.5 是「relax ENCUT=400 收敛、static ENCUT=520 上残余力 0.585 eV/Å」。
  现在两阶段同在 520 eV，同一问题以「relax 本身难收敛」的形式暴露出来 —— 说明
  旧数据的 0.585 不是单纯的截断差异，而是 x=0.5 构型的真实地貌。

**21:30 之后的进展（22:00 复核）**：`pt-x0.50-r0-isif3` 经过 18 步后单调下降到
max|F|=0.072，即将达到 −0.05；`r1-isif3` 仍在 0.54（13 步，仍在爬坡）；
`r0-isif8` 在 0.13–0.16 之间小幅震荡（16–17 步），比预期慢。
所以 x=0.5 的结论是「可收敛，但需要 20–30 离子步，且不同实现/ISIF 的路径差别很大」，
而不是「不收敛」。

## 5sexies. x=0.50 r0 ISIF=3 完成：旧归档的定性结论被重现

| 量 | 本次（v2, 520 eV 两阶段, 4×4×4 MP, EDIFFG=-0.05） | 旧归档（08-21/09-04） |
|---|---|---|
| Hmix | **−263.74 meV/atom**（−25447 J/mol） | −249.07 / −217.01 meV/atom |
| V/atom | 16.981 | 17.018 |
| a/b | **1.2496** | 1.37 |
| 角度 | 90.23 / 90.17 / 89.59 | 三斜 |
| 空间群 | **P1** | P1 |

**结论**：把起点换成 Vegard、两阶段统一 520 eV、k 网格固定后，x=0.5 的 ISIF=3
弛豫**仍然把立方胞拉成 a/b≈1.25 的近三斜胞**，Hmix 仍比 x=0.25/0.75 明显更负。
所以旧审计里「x=0.5 形状坏了」不能归因于模板晶格常数或网格散乱——它是这个
16 站点构型在 ISIF=3 下的真实行为。这也直接说明：**形状是否允许弛豫，是决定
x=0.5 混合焓的第一位因素，量级 100+ meV/atom**，远大于实现散差。

同时注意 x=0.5 的 Hmix（−264）与 x=0.25（−129）、x=0.75 相比并不对称——这是
SQS 有限尺寸 + 构型特定的效应，单点数据不足以判断是否需要额外实现平均。

### x=0.50 r0：ISIF=3 vs 8 单构型对照（已完成）

| | ISIF=3 | ISIF=8 | 差 |
|---|---:|---:|---:|
| Hmix (meV/atom) | **−263.74** | **−220.59** | **−43.15** |
| V/atom | 16.981 | 17.020 | +0.23% |
| a/b | **1.2496** | 1.0000 | — |
| 角度 | 90.23 / 90.17 / 89.59 | 90 / 90 / 90 | — |
| 空间群 | P1 | P1（占位无序） | — |

**这是本次实验最重要的单点**：同一构型、同一网格、同一截断，只因是否允许形状弛豫，
Hmix 相差 **43 meV/atom**（−25447 vs −21288 J/mol-atom）。体积几乎相同（0.23%），
所以这不是「体积弛豫」带来的，而是**剪切/轴长自由度**带来的。

43 meV/atom 与旧数据的实现散差（32 meV/atom）同量级甚至更大。结论：

> 在当前 16 站点 SQS 下，**ISIF 协议的选择（是否允许形状弛豫）对 Hmix 的影响，
> 不小于甚至大于换一个 SQS 实现的影响**。因此「多跑几个实现」在不锁定 ISIF 时
> 无法降低不确定度；必须先冻结 ISIF，再谈实现平均。

x=0.50 r1 ISIF=3 完成后，两个实现给出 **−263.74 / −274.23**（散差 **10.49 meV**、
a/b = 1.250 / 1.285），而 ISIF=8 的 r0 给出 −220.59。所以 x=0.5 上：

| 来源 | 量级 |
|---|---:|
| ISIF=3 与 ISIF=8 的差（同构型） | **43–54 meV/atom** |
| 实现散差（同 ISIF=3） | **10.5 meV/atom** |

ISIF 效应约是实现散差的 4–5 倍。这与旧审计「x=0.5 的实现差 32 meV」不矛盾：
旧的两次实现同时改了模板晶格常数与网格，本实验把这些变量固定后，实现散差降到 10.5，
剩下的主要不确定性就是 **ISIF 协议本身**。


## 5septies. 端点弛豫体积 vs Vegard 起点：Al 的 BCC 体积偏差很大

| 端点 | Vegard 起点 V/atom | 弛豫后 V/atom | 差 | 空间群 |
|---|---:|---:|---:|---|
| BCC-Al | 16.1160（mp-998860） | **17.005** | **+5.5%** | Im-3m |
| BCC-Nb | 18.2581（mp-75） | **18.171** | −0.5% | Im-3m |

Al 的 BCC 多形体在 MP 里的体积（16.116 Å³/atom）**不是** PBE/520 eV 下的 BCC-Al
平衡体积；本配方下 BCC-Al 弛豫到 17.005 Å³/atom。这意味着：

- 用 MP 体积做 Vegard 起点对 Al 富侧（x=0.75）会偏密约 4%（线性混合后 x=0.75 起点
  16.65 vs 若用 17.005 应为 17.38）；
- 起点偏密不是致命的（ISIF=3 能弛豫回去），但如果将来改用 ISIF=2/8 锁体积，
  **起点体积就直接成为结果**，此时必须先把 Al 的 BCC 平衡体积测出来。

这条对「铺开到 21 个二元」是硬约束：Vegard 表里的每个 VPA 都必须先由本配方
弛豫确认，不能直接引用 MP 值。

## 5octies. x=0.75 的 ISIF 对照（r0 完成）

| | ISIF=3 | ISIF=8 | 差 |
|---|---:|---:|---:|
| Hmix (meV/atom) | **−243.79** | **−195.42** | **−48.37** |
| V/atom | 16.556 | 16.603 | +0.28% |
| a/b | **1.3406** | 1.0000 | — |

与 x=0.25（−13.5）和 x=0.50（−43.2）并列，ISIF 效应随成分增大：
x=0.25 → 13.5，x=0.50 → 43.2，x=0.75 → **48.4 meV/atom**。

即 **Al 富侧与等原子比的形状破缺最严重，Al 贫侧较轻**。

对 Redlich-Kister 拟合的杠杆（`f0 = x(1-x)`，`f1 = f0(2x-1)`）：

| x | f0 | f1 |
|---|---:|---:|
| 0.25 | 0.1875 | **−0.09375** |
| 0.50 | 0.25 | 0 |
| 0.75 | 0.1875 | **+0.09375** |

ISIF 切换造成的 Hmix 变化是 x=0.25 **−13.5**、x=0.75 **−48.4** meV/atom。
代入最小二乘：

实际对三个点做 RK 最小二乘（ISIF=3 与 8 各一套，见 §10），得到：

```text
ISIF=3 : L0 = −99648 J/mol-atom   L1 = −59012 J/mol-atom   RMSE = 8.56 meV/atom
ISIF=8 : L0 = −82336 J/mol-atom   L1 = −41085 J/mol-atom   RMSE = 5.36 meV/atom
差     : ΔL0 = −17312            ΔL1 = −17927  J/mol-atom
```

即 **仅切换 ISIF 协议，L0 与 L1 各偏移约 1.7–1.8×10⁴ J/mol-atom**（约 175 meV/atom）。
**在冻结 ISIF 之前，任何 L0/L1 数值都不能算「收敛」。**

## 5nonies. x=0.50 的完整 2×2 对照：ISIF=8 的实现散差比 ISIF=3 小一个量级

| 任务 | Hmix (meV/atom) | a/b | V/atom |
|---|---:|---:|---:|
| `pt-x0.50-r0-isif3` | −263.74 | 1.2496 | 16.981 |
| `pt-x0.50-r1-isif3` | −274.23 | 1.2848 | 16.972 |
| `pt-x0.50-r0-isif8` | −220.59 | 1.0000 | 17.020 |
| `pt-x0.50-r1-isif8` | −219.58 | 1.0000 | 17.044 |

| 量 | ISIF=3 | ISIF=8 |
|---|---:|---:|
| 实现散差（r1−r0） | **10.49** meV/atom | **1.01** meV/atom |
| a/b 散差 | 0.035 | 0 |

**这是本次实验的第二个关键结论**：把形状锁死后，同一成分的不同 SQS 实现给出几乎
相同的能量（1 meV 级）；而允许形状弛豫时，两个实现落到**不同的非立方局部极小**
（a/b = 1.250 vs 1.285），能量差 10.5 meV。

也就是说：ISIF=3 下的「实现散差」**主要不是构型差，而是形状弛豫路径差**。
这直接否定了「多跑几个实现就能把误差降到几 meV」的设想——只要形状自由，
重跑的就不止是构型，也重跑了一次对形状极小值的选择。

## 6. 未改动与未决定

- 既有 6 个 `data/endmembers/*/*-sqs.json` 与 `sqsflow/` **未被读取或覆盖**；
- `main_sqs.py` 的 `SQS_RECIPE_VERSION` 仍为 `main_sqs-v3`，**未改生产默认**；
- 唯一代码改动：`SqsCalculationMaker` 允许 `relax_incar["ISIF"]` 覆盖（默认仍 3）并支持显式
  `relax_kpoints/static_kpoints`；`SqsMixingWorker` 透传；更新
  `tests/test_sqs_workflow.py::test_relax_maker_uses_full_cell_relaxation` 以反映新语义。
- **待用户决定**：本实验结果是否作为新生产 recipe；是否铺开到池内 21 个 BCC 二元
  （需先补 Cr/Hf/Ta/Zr 的 BCC 模板，并决定多元 SQS 覆盖阈值 U4）。

## 7. 与端基总数的关系

7 元素池（Al Cr Hf Nb Ta Ti Zr）端基总数为 **84**（BCC/B2 28 + FCC/L1₂ 49 + SER 7），
见 `config/dfpt_qha_batches/MANIFEST.md` 与 `scripts/legacy_qha_pool/build_pool_structures.py`。
「847」不在仓库任何文件中记录；经用户确认按 **84** 推进。

## 10. 最终结果（14/14 完成，2026-11-02 00:15）

参考能量（v2 端点，`ENCUT=520 / 4×4×4 MP / EDIFFG=-0.05`）：

| 端点 | E/atom (eV) | V/atom (Å³) | 空间群 |
|---|---:|---:|---|
| BCC-Al | **−3.653166** | 17.005 | Im-3m |
| BCC-Nb | **−10.215556** | 18.171 | Im-3m |

### 10.1 全部 12 个 SQS 点

| 任务 | Hmix (meV/atom) | Hmix (J/mol-atom) | a/b | V/atom |
|---|---:|---:|---:|---:|
| x0.25 r0 ISIF=3 | −129.11 | −12457 | 1.1177 | 17.612 |
| x0.25 r1 ISIF=3 | −129.11 | −12458 | 1.1182 | 17.607 |
| x0.25 r0 ISIF=8 | −115.58 | −11152 | 1.0000 | 17.637 |
| x0.25 r1 ISIF=8 | −115.58 | −11152 | 1.0000 | 17.637 |
| x0.50 r0 ISIF=3 | −263.74 | −25447 | 1.2496 | 16.981 |
| x0.50 r1 ISIF=3 | −274.23 | −26459 | 1.2848 | 16.972 |
| x0.50 r0 ISIF=8 | −220.59 | −21284 | 1.0000 | 17.020 |
| x0.50 r1 ISIF=8 | −219.58 | −21186 | 1.0000 | 17.044 |
| x0.75 r0 ISIF=3 | −243.79 | −23522 | 1.3406 | 16.556 |
| x0.75 r1 ISIF=3 | −243.79 | −23522 | 1.3406 | 16.554 |
| x0.75 r0 ISIF=8 | −195.42 | −18855 | 1.0000 | 16.603 |
| x0.75 r1 ISIF=8 | −195.42 | −18855 | 1.0000 | 16.603 |

（`comparison.json` 是机器可读版本，含 `final_geometry`、`structure_checksum`。）

### 10.2 实现散差与 ISIF 效应的定量对照

| 成分 | 实现散差 ISIF=3 | 实现散差 ISIF=8 | ISIF 效应（同构型） |
|---|---:|---:|---:|
| x=0.25 | 0.004 | 0.0001 | **13.53** |
| x=0.50 | **10.49** | **1.01** | **43.15 / 54.65** |
| x=0.75 | 0.00 | 0.00 | **48.37** |

x=0.25 与 0.75 的两套实现同构（§5ter），其「散差」只是数值噪声。

### 10.3 RK 拟合（`x(1-x)[L0 + L1(2x-1)]`，三点各取实现平均）

| 协议 | L0 (J/mol-atom) | L1 (J/mol-atom) | RMSE (meV/atom) |
|---|---:|---:|---:|
| **ISIF=3** | **−99648** | **−59012** | 8.56 |
| **ISIF=8** | **−82336** | **−41085** | **5.36** |
| 归档（2026-09-04，模板 2.8597 + auto k） | −88278 | −71050 | 9.31 |

三条可核查的结论：

1. **ISIF 协议本身造成 L0、L1 各约 1.7–1.8×10⁴ J/mol-atom 的偏移**，
   大于归档值与本次任一协议的差。
2. **ISIF=8 的拟合残差更小**（5.36 vs 8.56 meV/atom），因为它把 x=0.5 的非立方
   极小排除掉了——残差小是模型一致性，不代表更接近真实无序固溶体。
3. 归档的 L0（−88278）落在两个协议之间，是「混合了形状破缺与未破缺构型」的
   产物；它不能作为任何一个明确定义的量使用。

### 10.4 结论与待决

**这次实验唯一能直接支撑的决定是**：SQS-mix 的 recipe 必须先冻结 ISIF，再谈
实现平均或铺开体系。当前证据倾向于：

- 若目标是 **0 K 无序固溶体混合焓（零压、允许形状弛豫）** → 用 ISIF=3，
  并接受 x=0.5 需要更多实现（散差 10.5 meV/atom）；
- 若目标是 **立方约束下的构型平均（CALPHAD 常规做法，形状由相模型给定）**
  → 用 ISIF=8，实现散差降到 1 meV/atom，且与模型的立方对称自洽。

两者都能自洽，但**必须二选一并写进 recipe**；混用会把 1.7×10⁴ J/mol-atom 的
协议差异带进 TDB。这个选择属于科学决策，需要用户确定。

**未做的事**：没有把任何结果写成 `*-sqs.json`（生产契约）；没有改
`main_sqs.py` 的默认 recipe；没有铺开到其余 20 个池内 BCC 二元。

## 11. 文献依据与冻结决定（2026-11-02，用户确认）

### 11.1 结论修正：ISIF 选择不是"纯属惯例"，有直接文献依据

此前（2026-10-27 溯源）认为"文献无 ISIF 讨论、纯属惯例"。对四个模型
（deepseek-v4.1-flash / glm-5.3 / metaso / gpt-6-luna）输出做原文逐字核验后，
该结论被推翻。核心依据两份 PDF（均在 `../papers/`，文本层完整）：

**Ghosh, van de Walle, Asta, *Acta Mater.* 56, 3202 (2008)**，DOI **10.1016/j.actamat.2008.03.006**：

> "Starting with these ideal SQS structures, relaxations are carried out in the
> following three steps: (i) step I involves only volume relaxation ... (ii) step II
> involves both volume and ionic relaxations, keeping the shape of the unit cell
> fixed with the geometry corresponding to the ideal lattice structure; and (iii)
> step III involves full relaxation."

> "We observe that the CE results generally agree better with the SQS energies
> obtained without cell shape relaxation than with the fully relaxed SQS energies.
> The SQS energies obtained after relaxing ion positions and cell volume (but not
> cell shape) are arguably the most representative of the true disordered state,
> since the latter does not exhibit any macroscopic anisotropy in the cell shape
> relaxations."

Step II 自由度 = {体积, 离子位置, 形状锁定} = **VASP ISIF=8**（wiki 权威映射，非 ISIF=2）。
全文 **0 处** "ISIF" 字符串——作者用物理自由度描述，未写 VASP 标签。

**Shin et al., *CALPHAD* 30, 375 (2006)，Hf-Si-O**：

> "If the fully relaxed final structure does not have the same crystal structure as
> initial input, it is not the phase of interest any longer. Thus it is necessary
> to force the structure to keep its parent symmetry."

Table 7（β-Hf bcc SQS）：全弛豫 FR 全部失去 bcc 对称（→ Pm / C2/m），对称保持 SP
全部保持 Im-3m；差至多 140 kJ/mol-atom；FR 被排除。**注意 Shin 的 SP ≠ ISIF=8**：
SP 是"离子固定、仅体积（bcc）/体积+c/a（hcp）"，≈ISIF=7 语义。Shin 支持的是**判据**
（弛豫不能离开母相晶体结构），不是 ISIF=8 这个标签。

**Zhong, Yang, Liu, *CALPHAD* 29, 303 (2005)**：唯一明文写 ISIF=7/6/3 的 SQS 混合焓
论文，但未给普适理由——(a) 级，仅作"有人在混合焓里明文比较过不同 ISIF"的旁证。

### 11.2 版本时间线更正

ISIF=8 自 **VASP 6.4.1 = 2023-04-07** 起可用（VASP 官方 wiki），**不是** 2024。
2005/2008/2021 年论文不可能使用该标签，但可用等价自由度（Ghosh Step II 即此）。

### 11.3 引文更正

- Ghosh DOI 正确是 **10.1016/j.actamat.2008.03.006**；deepseek 输出中的
  `10.1016/j.actamat.2008.02.021` 是 Morgeneyer 等（Al 合金韧性），非 Ghosh。
- Zunger SQS 奠基文献是 **PRL 65, 353 (1990)**（及 PRB 42, 9622），**不是** PRB 41, 369。

### 11.4 冻结决定（用户确认 2026-11-02）

**主方案：ISIF=8（立方约束构型平均）；必须报告的敏感性对照：ISIF=3。**

三条独立支撑：

1. **Ghosh 2008**：Step II（≡ISIF=8）"最代表真实无序态"、与 CE 吻合最好；
2. **Shin 2006**：全弛豫若离开母相 → 不是该相，必须保持母相对称；
   BCC-Al-Nb 实测 ISIF=3 拉成 a/b=1.12–1.34，已明显漂离 bcc；
3. **本次受控实测**：同构型 ISIF 效应 13.5 / 43–55 / 48.4 meV/atom，是 ISIF=8
   实现散差（1 meV）的 4–5 倍；RK ΔL0=−17312、ΔL1=−17927 J/mol-atom。

**不要**写成"文献普遍采用 ISIF=8"（不准确）或"文献完全没有讨论"（已被推翻）。
推荐措辞：本工作采用 ISIF=8 作为主方案，并用 ISIF=3 进行敏感性对照，依据是
Ghosh 等 (2008) 对 SQS 弛豫自由度的论证与 Zhong 等 (2005) 的对比先例；两种约束
引起的 Hmix 及 RK 参数变化作为方法学敏感性结果报告。

**下一步**（验证矩阵，见 `docs/SQS-ISIF8-验证矩阵-20261102.md`）：
ISIF=2/7 自由度分解诊断 + 端元参考态一致性核对 + 32 站点有限尺寸 spot-check，
通过后才进入放量（池内 BCC 二元），不直接放量。
