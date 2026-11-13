# Plan B+：名义磁性 baseline 详细执行计划

**版本**：2026-11-12
**工作线位置**：`L2 / L3 / L4 / L6` 跨线交付；受 `WORK_LINES.md` §0.1 的 Plan B+ 定义约束。
**性质**：执行计划与准入契约，不是新计算结果；本文件不自动批准 VASP/Slurm 作业。
**当前状态**：B0 科学/契约决策已于 2026-11-12 冻结；B0.1 canonical phase 与 dual-reference
默认路径迁移已完成并通过零机时测试。下一零机时任务是 B1 artifact/admission ledger；B0/B0.1
完成不代表 B1–B6 已完成。

## 0. 一句话定义

Plan B+ 的目标不是证明完整磁性热力学已经解决，而是交付一个可复现、可审计、范围明确的**名义磁性 baseline**：

```text
冻结 density=200
  → 统一 MAGMOM 初始化 + 显式磁态分支标签
  → 只接收模式空间和参考态可解释的端基/SQS
  → 不伪造 TC/TN/BMAGN
  → ESPEI/TDB 只拟合 scoped、通过契约的子集
  → conditional_metastable / blocked 保留在隔离清单
  → FCC_L12-Al-Zr-Ti 九端基最小闭合切片
```

它可以支撑方法开发、基线相图和后续 Plan A 回迁，但不能被称为“完整 7 元素最终磁性 TDB”。

**VASP 自旋硬约束**：Plan B+ 所有端点、DFPT、SQS、静态对照和磁态探针的 INCAR 一律使用
`ISPIN=2`。非磁分支通过零/近零的初始和收敛 site moments 表达，不能用 `ISPIN=1` 代替；
`ISPIN=1` 也不能被标记为真正的 PM/DLM 参考。

## 1. 交付边界

### 1.1 保留的科学对象

- 7 元素池仍保留：`Al Cr Hf Nb Ta Ti Zr`；不因为当前磁态困难而静默删 Cr。
- BCC/B2、FCC/L1₂、SER 的结构角色不改变。
- 假想端基允许作为 CEF 插值对象；“假想”不等于“无效”。
- 端基必须带结构、体积窗口、磁态、振动近似、温度域和参考态 provenance。

Plan B+ 的初始 scoped profile 可以不包含 Cr：可以暂不纳入 Cr 的 DFT-SER，以及依赖该
Cr-SER/Cr 端点参考的相关 DFPT 端基和 SQS 混合项。这里是交付范围裁剪，不是把 Cr 从全局
研究元素池删除。B0 初始 profile 已冻结为不保留 Cr 的 `GHSERCR`/`GBCCCR`/`GFCCCR`
等函数和相关参数；未来重入 Cr 时必须显式选择 SGTE-SER 或 DFT-SER，并在 profile registry 和
provenance 中记录，不能同时无说明地混用两套 Cr SER。

### 1.2 Plan B+ 暂不承诺的对象

- 不承诺所有软模端基都有真实有限温自由能。
- 不承诺 Cr 体系的统一磁性参考态已经闭合。
- 不承诺所有端基都有单值 `TC/TN/BMAGN`。
- Plan B+ 明确允许不输出 `TC/TN/BMAGN`；缺少这些参数不构成失败，但不得错误激活有限温 CALPHAD 磁性项。
- 不承诺 1000 K 以上的 QHA 数值可直接外推。
- 不承诺部分端基矩阵可以直接组成完整 7 元素生产 TDB。

### 1.3 生产 k 网格协议

生产协议冻结为：

```text
atomate2 reciprocal_density = 200
```

不再在 Plan B+ 内部反复改成显式固定网格或另一个 density。每个实际 artifact 必须记录：

- 实际生成的 KPOINTS 网格整数；
- Gamma/Monkhorst scheme；
- shift；
- reciprocal density；
- 结构、输入和 KPOINTS fingerprint。

实际网格审计是 provenance/收敛问题，不自动变成重新选择生产协议的问题。

### 1.4 Plan B+ 初始温度域

Plan B+ 允许先限制在已验证的 QHA 温度域，默认声明为 `0–1000 K`，除非具体 profile 有更窄的
证据范围。1000 K 以上不冻结 `G(T)` 继续外推；若需要更高温，必须单独建立 SGTE/表达式外推方案，
并重新验证温度域。温度域是 profile 的硬字段，不是报告末尾的备注。

## 2. 状态机与准入语义

Plan B+ 不使用单一的 `production_ready` 作为科学结论。必须区分“QHA 候选”“可用于拟合”和“TDB 已验证”：

| 状态 | 含义 | 能否进入 baseline 拟合 |
|---|---|---|
| `qha_candidate` | 来源、数值、体积映射、QHA/模式审计通过；尚未完成 SQS/拟合/TDB 契约 | 不能直接拟合 |
| `fit_eligible` | 已通过 scoped phase profile、参考态、SQS/H_mix 和温度域门 | 可以进入 scoped baseline 拟合 |
| `tdb_validated` | TDB 装配、phase/type、单位、round-trip 和 pycalphad 激活均通过 | 可以作为已验证的 scoped baseline 发布 |
| `conditional_metastable` | 假想/亚稳定对象有可解释数据，但软模、磁态或温度域存在明确条件 | 默认不进入平衡生产 TDB；可进单独 baseline/敏感性输出 |
| `magnetic_reference_unresolved` | 不同磁态分支或端点/SQS参考无法匹配 | 不可以拟合磁性/混合参数；保留原始证据 |
| `blocked` | 数据不完整、模式不可比、结构/单位/来源失败或下游契约失败 | 不可以 |

`tdb_validated` 不是“最终 Plan A 已解决”；它只表示在声明的 scoped profile、磁性模型和温度域内完成了 Plan B+ 的下游验收。

状态必须带 `reason_codes`，至少包括：

```text
missing_artifact
volume_mapping_uncertain
soft_mode_noncomparable
mesh_mode_sample_warning
magnetic_branch_unresolved
endpoint_reference_mismatch
tc_not_validated
temperature_domain_limited
phase_activation_missing
scope_profile_incomplete
magnetic_term_disabled
actual_kpoints_unrecorded
```

## 3. 磁态契约 v1

### 3.1 统一的是协议，不是强行统一结果

所有端点/SQS/静态分支都必须记录：

```text
state_label: NM | FM | AFM_A | AFM_B | PM_proxy | multi_branch
initial_moments: per-site signed values, unit mu_B
final_site_moments: per-site signed values, unit mu_B
total_moment_muB
energy_sigma0_eV_per_cell
branch_id
source_outcar / source_run_id
```

`PM_proxy` 只能表示名义代理，不得写成真正 DLM/顺磁 DFT。`ISPIN=1` 也不得自动标成 PM。
所有这些分支仍由 `ISPIN=2` 的 VASP 计算产生；非磁分支只是自旋极化计算收敛到零/近零矩。

### 3.2 Plan B+ 的磁态选取规则

对非 Cr 体系：

- 使用统一 MAGMOM 初猜；
- 若所有体积/分支收敛为零矩或弱矩且无分支竞争，记录为 `nominal_nonmagnetic`；
- 仍保留体积扫描，不从平衡胞单点外推全 EOS。

对含 Cr 体系：

- 至少检查 NM、FM 和一个明确 AFM 子晶格初猜；
- 结构、体积和电子协议固定，比较收敛分支的 `energy_sigma0` 和 site moments；
- 近简并分支不能静默丢弃；
- 若 endpoint 与 SQS 的最低分支无法用同一规则匹配，状态为 `magnetic_reference_unresolved`。

### 3.3 Plan B+ 的磁性自由能处理

Plan B+ 的默认磁性模型必须明确写成：

```text
magnetic_model = nominal_spin_polarized_0K_only
calphad_finite_temperature_magnetic_term = disabled
```

即只保留名义的 0 K 自旋极化电子能贡献，不添加未经验证的 CALPHAD 磁熵项；TDB 不写 `TC/TN/BMAGN`，也不激活 IHJ/Xiong 有限温磁性贡献。

因此：

- 没有通过 TB2J Gate 的端基，不写单值 `TC/TN`；
- `J`、`TC`、`TN`、`BMAGN` 不互相替代；
- 如果未来接入 `TC/TN/BMAGN`，必须重新审计 DFT 能量与磁性项的双计数；
- 没有磁性参数不等于磁性项已经安全关闭；B6 必须检查 TDB 的 `TYPE_DEFINITION`/phase type 是否未错误激活有限温磁性模型；
- 磁性未闭合不等于端基删除，而是进入 `conditional_metastable` 或 `magnetic_reference_unresolved`。

## 4. 阶段计划

### B0：冻结范围与契约（零机时）

**目标**：先确定“baseline 到底承诺什么”。

交付物：

- `magnetic-reference-contract-v1`；
- endpoint/SQS/TDB 状态枚举和 reason codes；
- `reciprocal_density=200` 生产协议说明；
- Plan B+ 温度域声明，默认不超过 QHA 实际验证域；
- Plan A 回迁字段清单：哪些 provenance 以后可被更严格模型复用。

通过条件：

- 用户确认 Plan B+ 不生成伪造 `TC/TN/BMAGN`；
- 用户确认部分结果不能称为完整 7 元素最终 TDB；
- 用户确认 Cr 保留但允许 conditional 隔离。

### B1：全池 artifact 和 QHA 准入审计（零 VASP）

**目标**：把“80/84 有结果”转换成可消费状态。**（2026-11-13 更新：池已 84/84，见 `DFPT-QHA池完成-20261113.md`）**

审计字段：

- artifact 来源、run_id、镜像/本地身份和 hash；
- 7 体积完整性和 volume/index 映射；
- `qha_applicability`；
- q-weighted `number_of_modes` / `number_of_integrated_modes`；
- 软模、数值 unresolved、Gamma、incommensurate 标记；
- 体积扫描的磁态证据；
- temperature domain、EOS window、conditional/free-energy 字段。

状态规则：

- harmonic 且模式空间完整、来源完整：`qha_candidate`；
- 有软模但可解释：`conditional_metastable`；
- q-weighted 模式无法比较或体积配对不明：`blocked`；
- 只有无权 mesh 样本变化，不直接否决，但加入 `mesh_mode_sample_warning`。

Plan B+ 的生产 harmonic QHA 硬门是：

- 所有目标体积使用同一 primitive cell 定义、同一 mesh 权重和同一体积映射；
- `number_of_modes` 与 `number_of_integrated_modes` 来自同一 phonopy/thermal-properties 契约；
- 生产候选中每个体积不得存在被 cutoff 排除的模式；
- 任一体积存在被排除模式，进入 `conditional_metastable`；不同体积积分模式数不一致且无非谐方案，进入 `blocked`；
- 无权 mesh 样本的 5% 只作预警，不能替代加权硬门。

交付物：

- `endpoint-admission-report.json`；
- `endpoint-admission-report.md`；
- 每个 endpoint 的状态、原因和可消费字段列表。

### B2：统一磁态账本（零机时优先）

**目标**：不重新假设磁态，先把现有证据统一成同一 schema。

对每个 endpoint：

- 平衡胞磁态；
- 七体积磁态；
- 初始 MAGMOM；
- 最终 site moments；
- branch_id；
- energy source and unit；
- 与 SQS/endpoint 的匹配关系。

对每个 SQS 实现：

- realization_id；
- chemical configuration hash；
- magnetic initial state；
- final branch；
- energy and residual force；
- 是否可以与端点参考同协议相减。

交付物：

- `magnetic-reference-ledger.json`；
- `magnetic-reference-ledger.md`；
- `magnetic_reference_unresolved` 列表。

### B3：小规模磁态控制实验（先小后大）

不直接放量 21 个二元。先选最有信息量的代表：

| 类别 | 代表 | 目的 |
|---|---|---|
| 非 Cr、体积诱导磁态 | BCC-Hf-Ti-2 | 检验体积磁态与软模耦合的标记方式 |
| Cr、强磁且 W90 有证据 | BCC-Cr-Hf-2 或 BCC-Cr-Ti-2 | 固定 FM/AFM/NM 分支协议 |
| Cr、SQS 已出现大分歧 | Cr-Hf、Cr-Ti | 判断是初猜问题、实现问题还是化学无序磁态问题 |
| FCC/L1₂ Cr | FCC-Cr-Ta-4 或 FCC-Cr-Ti-4 | 检查端基磁态与 W90/TB2J 分支关系 |

每个代表只改变一个变量：

- 固定结构，改变磁态初猜；
- 固定磁态，改变 SQS realization；
- 固定 realization，改变收敛/精度协议。

停止条件：如果同一化学结构在合理分支之间能量差大于约 `5–10 meV/atom` 且分支无法被唯一规则选定，
该体系进入 `magnetic_reference_unresolved`，不继续假装可以拟合单一混合焓。

### B4：SQS-mix baseline 子集

生产协议固定：

- recipe = `main_sqs-v4`；
- double-relax；
- ISIF=8；
- MAGMOM 走统一 contract；
- `reciprocal_density=200`；
- 实际 KPOINTS 记录入 provenance；
- observation 使用 `energy_sigma0`、残余力、体积和 branch label。

顺序：

1. 先跑/收集 15 个非 Cr 二元作为 Plan B+ baseline 候选；
2. 先不把 6 个含 Cr 二元自动纳入拟合；
3. Cr 二元必须通过 B3 的 reference-match gate 后，才能进入 nominal H_mix；
4. 若 Cr 无法闭合，保留为 conditional SQS evidence，不静默从元素池删除。

15 个非 Cr 二元只是优先级集合，不自动构成可发布的 6 元素 BCC TDB；必须由
`phase-registry-v2.yaml` 声明元素集合、phase、sublattice、完整端基矩阵、unary/SER 参考和 SQS
覆盖后，才能成为闭合 scoped profile。旧 `phase-registry-v1.yaml` 只保留为历史迁移证据。

混合焓准入：

```text
H_mix = H_SQS(nominal branch) − Σ x_i H_endpoint(matching nominal branch)
```

端点/SQS 分支不匹配时，输出 `magnetic_reference_unresolved`，不生成 RK L0/L1。

### B5：Baseline ESPEI/CEF 拟合

只对通过 B1+B2+B4 且属于**闭合 phase profile**的 scoped 数据拟合。输入必须声明：

- 元素集合；
- phase/structure role；
- `phase-registry-v2.yaml` 中的完整端基矩阵；
- unary/SER 参考和 SQS 覆盖；
- endpoint set completeness；
- temperature domain；
- magnetic model = `nominal_spin_polarized_0K_only`；Plan B+ 默认关闭有限温 CALPHAD 磁性项；
- 哪些 endpoint/SQS 被排除以及原因。

ESPEI 不是物理修复器。它只能拟合通过契约的数据。缺少一个声明的端基不能靠增加 RK 阶数补齐；scope 不闭合就不能生成 `fit_eligible`。

输出至少包括：

- 参数值；
- 输入 artifact hash；
- 拟合 residual；
- omitted/conditional 数据列表；
- bootstrap/MCMC 或至少敏感性范围；
- 适用温度域。

### B6：TDB 装配和独立验证

em-tdb-v2 必须独立检查：

- phase registry；
- TYPE_DEFINITION 和 phase type character；
- G/L/TC/TN/BMAGN 参数语义；
- units；
- endpoint completeness；
- `conditional_metastable` 是否被错误升级；
- pycalphad 在目标温度读取并激活对应贡献；
- 1000 K 以上是否有明确外推，而不是冻结 G。

Plan B+ 的 TDB 如果不完整，文件名和 metadata 必须写明 `baseline`/`scoped`，不能只叫 `final.tdb`。如果有限温磁性项关闭，TDB 必须明确记录 `calphad_finite_temperature_magnetic_term=disabled`，并验证没有错误激活磁性类型。

## 5. Plan B+ 关键 Gate

| Gate | 问题 | 通过条件 | 失败动作 |
|---|---|---|---|
| B+0 | 范围是否明确 | 元素、phase、温度域、磁性承诺已写清 | 停止所有拟合 |
| B+1 | 来源和结构是否可信 | hash、run、volume mapping、schema 完整 | `blocked` |
| B+2 | QHA 模式是否可比 | 同 primitive/mesh/weight；所有生产体积 `number_of_integrated_modes == number_of_modes` | conditional 或 blocked |
| B+3 | 磁态是否可解释 | branch label、初末磁矩、参考态匹配 | `magnetic_reference_unresolved` |
| B+4 | SQS 能否形成 H_mix | endpoint/SQS 同一名义磁态协议 | 不生成 RK 参数 |
| B+5 | 拟合是否只消费合格输入 | `phase-registry-v2.yaml` 闭合、scope 端基集完整、residual 可接受 | 不输出 `fit_eligible` |
| B+6 | TDB 是否真的激活 | phase/type/units/pycalphad round-trip 通过，且磁性项按 Plan B+ 明确关闭 | 不输出 `tdb_validated` |

任何 Gate 失败都不能靠上游 `production_ready` 覆盖。

## 6. 资源与顺序

### 6.1 零机时阶段

先完成 B0–B2，再决定是否提交任何新的 VASP：

- 现有 QHA artifact 审计（**2026-11-13 已 84/84**）；
- 磁态账本；
- endpoint/SQS 参考匹配表；
- Plan B+ scope registry；
- em-tdb-v2 discovery dry-run。

### 6.2 小规模机时阶段

B3 只做 3–4 个代表体系，先验证磁态 contract 和收敛协议。若 B3 仍不能选出稳定分支，停止扩大到 21 对。

### 6.3 生产 baseline 阶段

只有 B0–B4 的协议门通过后，才进入 15 个非 Cr SQS 的小规模放量；Cr 二元单独走 conditional/validated 分支。B4 的实际生产数据收集不能与 B0–B4 的协议冻结混为同一“通过条件”。

## 7. 停止条件与 Plan A 回迁

Plan B+ 必须在以下情况停止扩张：

- 端点集合不足以支撑声明的 phase/element profile；
- q-weighted 模式不可比但没有非谐方案；
- Cr 的 endpoint/SQS 参考态无法匹配；
- TC/TN 跨 run 差异未能解释；
- TDB phase/type/temperature contract 未通过；
- ESPEI 只能靠高阶参数吸收上游物理矛盾。

回迁 Plan A 时保留：

- 所有原始 artifact 和 hash；
- branch labels 和初始/最终 site moments；
- omitted/conditional reason codes；
- KPOINTS 实际生成信息；
- ESPEI 输入/输出和 residual；
- TDB 参数 provenance。

Plan B+ 的成功标准不是“所有端基都被塞进一个 TDB”，而是：

> 能交付一个范围透明、可复现、不会把未解决磁性和软模问题伪装成已解决的 baseline，
> 并且所有 conditional 数据都能原路回迁到 Plan A。

## 8. 已冻结决策与工程任务

以下人工决策已冻结，不再作为待拍板项：

1. Plan B+ 允许只对 scoped phase/element subset 输出，不宣称完整 7 元素 TDB；
2. Cr 保留在全局元素池，但初始 profile 默认隔离；
3. Plan B+ 不输出 `TC/TN/BMAGN`，有限温 CALPHAD 磁性项关闭；
4. QHA 数据域为 `0–1000 K`，TDB 导出域为 `298.15–1000 K`；
5. `FCC_L12` 是首轮生产目标；
6. 最终 TDB 使用 `GHSERXX`，QHA 对齐使用 `DFT_QHA_SERXX`，公式为“减 DFT-SER、加 SGTE-GHSER”；
7. 新接口使用 Plan B+ artifact 状态和 canonical phase 名称，不对旧格式做隐式向后兼容。

后续工程任务是 B0.1，不是重新讨论科学范围：canonical phase migration、dual-reference schema
校验、admission ledger 和下游 adapter。

### 8.1 2026-11-12 B0 人工补充

人工已给出初始 profile 建议，并已落入
[`em-tdb-v2/docs/design/B0-PlanBplus契约冻结-20261112.md`](/nfs_hdd/2025/gaominliang/em-tdb-v2/docs/design/B0-PlanBplus契约冻结-20261112.md)：

- `elements = Al Hf Nb Ta Ti Zr`，Cr 仅在全局研究池保留；
- active phase bodies = `BCC_B2`（父相 `BCC_A2`）和 `FCC_L12`（父相 `FCC_A1`）；
- `BCC_B2` 使用 1a:1b = 0.5:0.5，`FCC_L12` 使用 1a:3c = 0.25:0.75；
- 温度域为 QHA 0–1000 K，TDB 导出域冻结为 298.15–1000 K；
- `FCC_L12` 是首轮生产目标，不只是代码解耦测试目标；但每个端基仍需通过独立 QHA/admission gate；
- 所有 VASP 计算 `ISPIN=2`，`magnetic_model=nominal_spin_polarized_0K_only`，有限温磁性项关闭；
- `unary50` 初始只保留六个 active elements 的 SGTE-GHSER lineage；QHA 对齐同时使用 DFT-SER/QHA
  reference 扣除内聚能，再加回 `GHSERXX`，而不是在最终 TDB 中并列混用 `GHSER` 与 `SER`；Cr 函数不保留。

人工原文的“BCC_A2 1a:1b=0.5:0.5”是命名笔误；B0 已按物理上正确的
`BCC_B2 1a:1b=0.5:0.5` 记录。`B2_BCC`/`L12_FCC` 到 canonical 名称的显式迁移进入 B0.1。

## 9. 2026-11-12 执行修订：B0.1、admission ledger 与 FCC_L12-Al-Zr-Ti

本节覆盖本文件前面关于“等待主管拍板”的旧表述；与当前 B0 契约冲突时以本节和
`em-tdb-v2/docs/design/B0-PlanBplus契约冻结-20261112.md` 为准。

### 9.1 阶段顺序

```text
B0       契约冻结                         已完成
B0.1     canonical name + dual-reference migration（契约迁移完成）
B1       B5070 mirror + 84-object ledger
B1.1     strict/conditional/blocked audit
B1.2     5% matrix analysis and q-weighted diagnostic report
B2       FCC_L12-Al-Zr-Ti 9-endmember slice
B2.1     FCC_A1 parent + SER/reference closure
B2.2     TDB candidate + pycalphad round-trip
C0       PhaseForgePlus independent binary/ordered-phase smoke
停止     不启动六元素 MACE、large SQS、ESPEI
```

### 9.2 B0.1 canonical migration

必须一次性修改 runtime registry、config、discovery、registry semantic checks、TDB renderer、
fixtures 和 tests：

- 新输出只能使用 `BCC_B2`、`FCC_L12`；
- `B2_BCC`、`L12_FCC` 只在明确 legacy adapter 中识别；
- 默认 runtime 不静默兼容旧 phase token；
- 新 artifact 必须写 `phase_registry_version=phase-registry-v2`；
- dual-reference schema 必须区分 `SGTE_GHSER` target 与 `DFT_QHA_SER` source；
- DFT-SER source 缺失时不能用 GHSER 静默替代，状态不得升级为 `fit_eligible`。

B0.1 的完成判据不是“旧数据能继续跑”，而是：默认 runtime/config/fixture/test 中不再把
`B2_BCC`/`L12_FCC` 当作生产 phase token；legacy adapter 默认关闭；registry v2 与 schema 成为默认
入口；现有 `BCC_A2`/`FCC_A1` 父相及 `BCC_B2 1a:1b=0.5:0.5`、`FCC_L12 1a:3c=0.25:0.75`
定义保持不变。历史 TDB、历史 docs 和 evidence 不批量改名。

B0.1 不提交新 VASP、不提交 Slurm、不启动 ESPEI。

**执行记录（2026-11-12，零机时）**：

- 默认 config 已指向 `phase-registry-v2.yaml`；fixtures/discovery/renderer 的新输出使用
  `BCC_B2`/`FCC_L12`；`B2_BCC`/`L12_FCC` 仅保留在 `registry/aliases.py` 的显式 adapter 及
  v1 历史 registry/evidence 中。
- 默认 config/discovery/registry semantics 均拒绝 legacy token；旧 registry 路径也不能作为默认输入。
- artifact envelope 已把 `reference_basis` 列为必需项；最终 unary kind 固定为 `SGTE_GHSER`，
  QHA alignment kind 固定为 `DFT_QHA_SER`，逐元素 DFT source/hash 缺失或指向 GHSER/unary50
  时 fail-closed。
- 验证：`em-tdb-v2` 的 `PYTHONPATH=src .conda/bin/python -m pytest -q` 为
  **270 passed / 8 warnings**；重点 registry/legacy/artifact 测试为 **48 passed**。
- 仍未完成：B1 的 84-object admission ledger、B1.1 strict/conditional/blocked 审计和 B1.2
  5%/q-weighted 报告；这些不能因 B0.1 测试通过而自动升级 artifact 状态。

### 9.3 当前镜像和账本

截至本计划修订：

```text
B5070 镜像端点：44
本地 + B5070 去重后：83/84
唯一未完成：FCC-Hf-Ti-4
JobId：2368
状态：RUNNING
```

`FCC-Cr-Zr-4`、`FCC-Ta-Ti-4`、`FCC-Ti-Ti-4` 已进入本地镜像和 MANIFEST；
`FCC-Hf-Ti-4` 在没有完整 `*-dfpt-qha.json`、7 个体积、11 个温度点和 mesh diagnostics 前只保留为 running。

执行规则：

- MANIFEST 可以先更新；
- `QHA曲线质量总览-20261112.md` 不得在 2368 完成前更新，也不得提前把 `FCC-Hf-Ti-4` 写成
  final QHA 质量总览行；它当前只能作为 running/待审计对象存在；
- 2368 完成后先执行 mirror verify 和 artifact admission，再重新生成 `--panel --curves --eos --gap`；
- `NO_RESULT` 不计入 5% 门通过数。

### 9.4 Admission ledger 与模式门

每个端基的 ledger 至少记录：

```text
artifact_id, source_cluster, source_path, source_sha256, run_id,
phase, elements, applicability, mode_gap, q_weighted_mode_count,
near_zero_risk, n_validated, v0_inside_sampled_window,
temperature_domain, artifact_status, status_reason_codes
```

严格 `qha_candidate` 条件为：

```text
harmonic_QHA_applicable
mode_gap = 0
near_zero_risk = false
n_validated = 7
V0 inside sampled window
source/hash/provenance complete
```

5% 门保持不变，不因 BCC 三元素矩阵缺失而全局放宽。三元素矩阵诊断结论：

| 矩阵 | 5% 门 | 诊断性最小放宽 |
|---|---|---:|
| BCC_B2 | 无完整三元素矩阵 | 无权 17.2757%；q-weighted 15.3034% |
| FCC_L12 | 已有完整 Al-Hf-Zr、Al-Ti-Zr 矩阵 | 当前 5% 已足够 |
| BCC_B2 + FCC_L12 | 无完整三元素矩阵 | 由 BCC_B2 瓶颈控制 |

`15.3034%` 只是当前 q-weighted force-constant/mesh 诊断下的阈值，不是生产硬门，也不是最终物理定律。

### 9.5 FCC_L12-Al-Zr-Ti 最小闭合切片

首轮切片选 `Al-Zr-Ti`，是因为现有元素池中最直接的 L1₂ 实验锚点恰好落在这三个元素上：Knipling 2008
报告 `Al₃Zr` 与 `Al₃(Zr₁₋ₓTiₓ)` 的亚稳 L1₂ 析出，并用 L1₂ 超点阵反射给出了结构证据。该锚点支撑本切片
采用 L1₂ 原型及 `(A)1a(B)3c` 的 1a/3c 占位方向语义；它不提供本数据库端基自由能的实验测量值。

但该锚点必须带着限定使用：实验对象是常规凝固的稀 Al 基体（`Al–0.1Zr`、`Al–0.1Zr–0.1Ti`，at.%）
中的时效析出相，L1₂ 是亚稳相并可能向平衡 D0₂₃ 转变；它不是完整高熵 L1₂ 合金，也不证明
`Al-Zr-Ti` 三元 FCC_L12 相区在全成分、全温区稳定。因此，首轮选 `Al-Zr-Ti` 是为了用最小的
`3×3` 有序端基矩阵闭合一个具有直接结构锚点的切片，**不是**宣称完整生产相图已经验证。九个
端基仍须逐项通过 QHA/admission gate，整条切片仍须通过参考态、phase/type 和 round-trip 门，
之后才可能升级 artifact 状态。

证据边界见：
[`RESEARCH_MAINLINE.md`](../../RESEARCH_MAINLINE.md) §1.2；
[`多元合金元素池与实验锚点证据汇报.md`](../../docs/多元合金元素池与实验锚点证据汇报.md) §2.4、§5、
附录 C（Knipling, Dunand & Seidman, *Acta Materialia* 56, 1182–1195, 2008）。

首轮生产目标固定为完整 `3×3` 有序端基矩阵：

```text
FCC-Al-Al-4   FCC-Al-Zr-4   FCC-Al-Ti-4
FCC-Zr-Al-4   FCC-Zr-Zr-4   FCC-Zr-Ti-4
FCC-Ti-Al-4   FCC-Ti-Zr-4   FCC-Ti-Ti-4
```

附带参考对象：

```text
SER-Al-1   SER-Zr-1   SER-Ti-1   FCC_A1 parent/reference
```

严格闭合条件：

```text
9 个 FCC_L12 端基全部为 qha_candidate
所有端基 mode_gap = 0
near_zero_risk = false
7/7 volumes validated
298.15–1000 K 温域一致
DFT_QHA_SER references 完整
FCC_L12 1a:3c=0.25:0.75
TDB phase/constituent/round-trip 通过
```

当前临时状态：`FCC-Al-Ti-4` 和 `FCC-Zr-Ti-4` 暂按 conditional；`FCC-Ti-Ti-4` 的远程完成结果
必须在镜像刷新后重新审计。九端基未全部通过时，不标 `fit_eligible`，交付 conditional baseline，
不扩张到其他 FCC_L12 端基。

### 9.6 PhaseForgePlus C0 smoke

PhaseForgePlus 只在独立环境中执行：

```text
官方 Pt-W 单次 objective evaluation
→ toy FCC_A1/FCC_L12 亚晶格解析
→ 外部独立 NEQ 数据
→ excess 参数白名单优化
→ em-tdb-v2 artifact/provenance wrapper
```

必须确认 `FCC_L12 1a:3c=0.25:0.75` 未被降为单亚晶格，GHSER/DFT-SER 未被改写，
不激活磁性项，且输出不得自动成为 `tdb_validated`。不接六元素 MACE、不接大规模 SQS、不接 ESPEI。

C0 的停止条件：官方 Pt-W smoke 不能复现、toy FCC_L12 解析后亚晶格 ratio 不是 `0.25:0.75`、
需要改写 GHSER/DFT-SER 才能运行、或输出 provenance 无法回接到 em-tdb-v2 artifact 时，立即停止；
不得以扩大 toy 系统、引入 MACE 或转入 ESPEI 来绕过失败。C0 通过也只允许进入独立的下游优化器
评估，不得自动升级任何 QHA/磁性/TDB 状态。

## 10. 下游接口与兼容策略

Plan B+ 下游接口是一次新契约重构，不保留旧格式的向后兼容适配。原因是此前尚未冻结具体的
ht-vasp → em-tdb-v2 数据格式契约；继续兼容多个旧字段会重新引入 `production_ready` 多源冲突、
QHA conditional/free-energy 混淆和磁性状态不一致。

em-tdb-v2 正式消费的 artifact 必须带：

- `artifact_status`：`qha_candidate` / `fit_eligible` / `tdb_validated` / `conditional_metastable` /
  `magnetic_reference_unresolved` / `blocked`；
- `status_reason_codes`；
- `scope_profile_id` 和闭合 phase registry；
- `magnetic_model`、`calphad_finite_temperature_magnetic_term`；
- `temperature_domain`；
- source schema/version、source path、sha256、units 和 provenance。

旧的 `production_ready`、多处嵌套的历史状态字段和旧 JSON 布局不作为 Plan B+ 正式输入；若需要
读取 legacy 数据，应走明确的 legacy 分支，不得静默适配到新契约。新契约变更不保证向后兼容，
以 schema version 和 profile registry 为准。

## 11. 架构审查结论（gpt-6.1-sol，2026-11-11）

本计划经 `gpt-6.1-sol` 只读审查后，结论为：**有条件批准进入 B0；不批准直接进入 B3 放量、B5 ESPEI 拟合或 B6 TDB 发布**。

审查要求已回写本计划：

1. 状态机拆为 `qha_candidate`、`fit_eligible`、`tdb_validated`、`conditional_metastable`、`magnetic_reference_unresolved`、`blocked`，避免上游候选被误读成生产完成；
2. scoped subset 必须是闭合的 `phase-registry-v2.yaml` profile，包含元素、phase/sublattice、完整端基矩阵、unary/SER 和 SQS 覆盖；15 个非 Cr 二元只是优先级集合，不自动构成完整 6 元素 TDB；
3. Plan B+ 明确为 `nominal_spin_polarized_0K_only`，关闭 CALPHAD 有限温磁性项；没有 `TC/TN/BMAGN` 不代表可以不检查 TDB 是否错误激活磁性模型；
4. q-weighted 模式数是生产硬门：同一 primitive/mesh/weight/体积映射，生产 harmonic 体积要求完整可比的积分模式空间；无权 5% 只作预警；
5. `reciprocal_density=200` 保持冻结，但实际 KPOINTS、POTCAR、NBANDS、KPAR/NCORE 和 fingerprint 必须进入 provenance；SQS 旧文档的“显式 KPOINTS 未做”已改为与该协议一致的“实际网格审计待补”。

在 B0 契约冻结完成前，不启动大规模 SQS，也不启动 ESPEI。
