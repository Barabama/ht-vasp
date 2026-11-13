# magnetic-state 全体积扫描 — 2026-11-10

> 结论先行：平衡体积判据有盲区，**已实测翻案 6 个端基**（其中非 Cr 3 个）。
> 扩展后的扫描器只读**已经存在的 OUTCAR**，没有新跑任何 VASP。
> 这**不是** spin screening——它没有换初始磁矩，只是把同一批 run 里已经写下、
> 但从来没人读的那六个体积读全了。

---

## 1. 为什么要全体积：平衡体积判据的盲区

`scripts/extract_magnetic_state.py` 原先只读一个文件：
`1-EOS_equilibrium_relaxation/OUTCAR.gz`。这个文件是一个 **ISIF=3 的 2/4 原子胞**，
在 84 端基池里它确实回答了"这个相的基态有没有磁矩"。但 QHA 消费的不是这个胞，
而是一条 **7 点 EOS**，每个体积都是一个独立收敛的 VASP 计算，各带各的磁矩。
只读平衡胞等于把七次收敛的结果丢了六次。

三个实测反例（都是本次扫描前就已存在于归档里的数据）：

| 端基 | 平衡胞（归档） | 全体积峰值 | 峰值出现在 |
|---|---|---|---|
| `BCC-Hf-Ti-2` | nonmagnetic, 0.000 μB | **0.956 μB** | vol7, V=45.62 Å³ |
| `FCC-Cr-Ti-4` | nonmagnetic, 0.000 μB | **2.808 μB** | vol7, V=73.01 Å³ |
| `BCC-Cr-Ta-2` | nonmagnetic, 0.000 μB | **0.363 μB** | vol7, V=34.52 Å³ |

而 `BCC-Hf-Ti-2` 在 T≥500 K 的 `equilibrium_volume_angstrom3` 恰好就是网格上的
V=43.06 Å³（第 6 个体积 / 0-based 索引 5）——那里已经有 0.817 μB。也就是说：
**高温 Gibbs 曲线所站的那个胞是磁性的，而 TDB 拿到的 `BMAGN=0` 来自另一个胞。**

（下文表格里的 `vol7` 一律指 7 点网格里第 7 个、也就是最大体积；`index` 字段是
0-based，所以 `index=6` 对应 `vol7`。）

### 1.1 更细的一层：平衡胞与 DFPT 体积是两个不同的计算

平衡胞 OUTCAR 与 DFPT 体积 OUTCAR **不是同一个 SCF**：

| | 平衡胞 (`1-EOS_equilibrium_relaxation`) | 体积 (`*-DFPT_volume_*`) |
|---|---|---|
| ISIF / IBRION | 3 / 2（变胞弛豫） | 2 / 8（DFPT，固定胞） |
| 原子数 | 2 或 4（recipe 胞） | 16 或 32（phonon 超胞） |
| NKPTS | 84–165 | 20–35 |
| MAGMOM | `4*3.0`（4 个位点） | `32*3.0`（32 个位点） |

所以两者的磁矩**不是同一道题的两次答法**：k 网格不同、胞不同、一个变胞一个不变。
`FCC-Cr-Ti-4` / `FCC-Cr-Ta-4` 正是这种分歧的极端：同一化学计量、同一体积附近，
平衡胞给 0.00 μB，DFPT 体积给 2.26 / 2.38 μB。两者能量只差 −5.7 / +10.3 meV/atom，
**不是基态竞争，是同一个近简并解被不同的 SCF 起点/网格选到了不同分支**。
这条分歧本身就是"现有 OUTCAR 的磁态证据在 k 网格与胞尺寸上不闭合"的直接证据。

---

## 2. 新字段语义（schema v1 → v2）

默认行为**不变**：不带 `--volume-scan` 时，平衡胞字段与 v1 逐字兼容
（`kind` / `mean_abs_muB` / `bmagn_ihj_muB` / `tc_sign` / `initial_moments` /
`source_sha256` 全都不动），schema 仍写 `htvasp-magnetic-state/v1`。

带 `--volume-scan` 时 schema 升到 `htvasp-magnetic-state/v2`，新增 `volume_scan` 段
（纯增量；v1 读者忽略它仍然正确）。

**一个必须防的丢失路径。** `magnetic-state.json` 不在版本控制里，而 `--pool` /
`--all` 的普通重跑会整份重写。如果普通重跑无条件写 v1，上一次 `--volume-scan`
留下的六个体积数据就会被静默抹掉——没有 git 能恢复。所以普通重跑会**读回已有记录，
把 `volume_scan` 段原样带过来**并打上 `volume_scan["carried_forward"]=true`；
`volume_scan_warning` 也一起带过来。重新跑一次 `--volume-scan` 才会真正刷新它。

如果新记录指向的 run 已经变了（mirror 刷新、重跑），带过来的段会被标
`volume_scan["stale"]=true` 并附一条 `note` 说明它属于哪个旧 run，
`volume_scan_warning` 同时被丢掉——避免把新的平衡胞磁矩和旧的体积序列配在一起。

### 2.1 `volume_scan` 顶层

| 字段 | 语义 |
|---|---|
| `available` | 是否读到了该 run 的**任何**体积 OUTCAR。`false` 时带 `reason`，不崩 |
| `run_id` | 体积来自哪个 run。**必须**是平衡胞记录同一个 run |
| `n_volumes_expected` / `n_volumes_scanned` / `n_volumes_with_moments` | 期望 / 读到 / 含磁矩块 |
| `volumes[]` | 每个体积一条记录，见下表 |
| `peak_abs_muB_any_volume` | 全体积中最大 `max|m|`（μB/atom，取该体积内单点最大） |
| `peak_volume_index` / `peak_volume_angstrom3` | 峰值所在的网格序号 / 体积 |
| `max_abs_muB_at_gibbs_volume` | **G(T) 实际选中的那个体积**的磁矩，对温度取最大 |
| `at_equilibrium_volume[]` | 逐温度的 `{temperature_K, volume_index, volume_angstrom3, max_abs_muB, mean_abs_muB}` |

### 2.2 `volume_scan.volumes[]`

| 字段 | 语义 |
|---|---|
| `index` | **在按体积排序后的网格里的位置**（与 `free_energies_eV[i]` 同一索引） |
| `volume_angstrom3` | 该体积，换算到 recipe 胞（2 或 4 原子），与 `analysis["volumes"]` 同尺度 |
| `n_imaginary` / `n_modes` | analysis 里那套 12×12×12 插值网格诊断（不是新算的） |
| `moments_muB` | 该体积 OUTCAR 最后一个 `magnetization (x)` 块的逐位点 `tot` |
| `max_abs_muB` / `mean_abs_muB` | 该体积的逐位点最大 / 绝对值平均 |
| `status` | 该体积的 stability verdict（`finite_q_soft_mode` 等） |
| `volume_job_index` | jobflow 的原始 job 序号，便于回查目录 |
| `source_outcar` | 该体积 OUTCAR 路径（仓库相对） |

### 2.3 一个必须说清的索引陷阱

`analysis["volumes"]` 按体积排序，`mesh_diagnostics` 和 `volume_stability` 也按体积排序，
但每一条里还带着**出生时的 jobflow job 序号**，而这个序号不等于它在排序后的位置。
`BCC-Hf-Ti-2` 的列表顺序是 `1, 2, 3, 0, 4, 5, 6`。按 job 序号配会把"体积 0 的虚频数"
配到"体积 3 的磁矩"上，而且曲线看起来仍然平滑。所以 `index` 一律取**位置**，
原始 job 序号单独记在 `volume_job_index`。

### 2.4 `volume_scan_warning`

当平衡胞判为 `nonmagnetic` 但 G(T) 体积（或任意体积）≥ 0.2 μB 时，记录多一个
`volume_scan_warning` 字符串。它不改 `kind`——`kind` 仍然只描述平衡胞，
因为改 `kind` 会悄悄改变所有下游（`main_w90` 按 `kind` 决定要不要起磁性分支）。

### 2.5 覆盖与镜像

- 本地 40 个端基有体积 OUTCAR；B5070 镜像再有 41 个（只有 `FCC-Al-Al-4` 两边都有）。
  合计 **80/84**（2026-11-10 时点）。**2026-11-13 已 84/84 完成**，见
  [`DFPT-QHA池完成-20261113.md`](DFPT-QHA池完成-20261113.md)。
- 新脚本 `scripts/mirror_volume_outcars.py` 只按"镜像里最新 `ok=True` analysis 所属的那个 run"
  拉取 `*-DFPT_volume_*/<task>/OUTCAR.gz`（每个约 250 kB，7 个/端基，共 287 个、约 74 MB）。
  已存在且大小一致的跳过；大小不一致**绝不覆盖**，只报告。
- 4 个仍然没有 volume_scan 的端基：见 §5。

---

## 3. 全池结果

分两个口径。"84 池"是全部端基；"63 池"是砍掉含 Cr 后的无 Cr 子集。

| 口径 | 端基 | (a) 有 volume_scan | (b) peak ≥ 0.2 μB | (c) peak ≥ 0.2 且归档 nonmagnetic |
|---|---|---|---|---|
| 84 池 | 84 | 80 | 20 | 6 |
| 63 池（无 Cr） | 63 | 60 | 3 | 3 |

峰值门槛 0.2 μB 是**诊断门槛**，不是物理判据：它比 VASP 的数值噪声（≈0.01 μB）
高一个量级，又远低于 Cr 的 2–3 μB。选它只是为了不让 0.01 μB 的尾巴淹没名单。

### 3.0 重跑顺带补齐的记录

`magnetic-state.json` 的覆盖从 62 补到 **82/84**（新生成 20 份）。这 20 份的
平衡胞 `kind` 分布是 18 nonmagnetic + 2 ferromagnetic；新增的 2 个磁性是
`FCC-Ti-Cr-4`（平衡胞 0.338 μB，配方却写 `nonmagnetic` → 触发既有 warning）与
`FCC-Cr-Zr-4`（0.856 μB）。两份此前都根本没有记录。

原有 62 份的平衡胞 `kind` **一个都没变**（合计仍是 67 nonmagnetic /
13 ferromagnetic / 2 antiferromagnetic）——本次只在它们里面加了 `volume_scan` 段。
`initial_moments`、`source_outcar`、`source_sha256` 也全部原样保留，
所以 `main_w90.per_site_moments()` 的起点与顺序校验不受影响。

### 3.1 (c) 逐个列出：峰值 ≥ 0.2 μB 而平衡胞判 nonmagnetic

| 端基 | 峰值 max\|m\| | 峰值体积 | 峰值 V/V0 | 该体积是 G(T) 取值点？ | G(T) 体积的 max\|m\| |
|---|---|---|---|---|---|
| `FCC-Cr-Ta-4` | 2.905 | 79.83 Å³ (vol7) | 1.165 | 峰值体积选中：否 | 2.519 |
| `FCC-Cr-Ti-4` | 2.808 | 73.01 Å³ (vol7) | 1.158 | 峰值体积选中：否 | 2.262 |
| `BCC-Hf-Ti-2` | 0.956 | 45.62 Å³ (vol7) | 1.157 | 峰值体积选中：否 | 0.817 |
| `BCC-Ti-Zr-2` | 0.886 | 46.41 Å³ (vol7) | 1.158 | 峰值体积选中：否 | 0.676 |
| `BCC-Ti-Ti-2` | 0.734 | 39.86 Å³ (vol7) | 1.157 | 峰值体积选中：是 | 0.734 |
| `BCC-Cr-Ta-2` | 0.363 | 34.52 Å³ (vol7) | 1.157 | 峰值体积选中：否 | 0.009 |

逐个体积的磁矩曲线（μB/atom，`V: max|m|`）：

```text
FCC-Cr-Ta-4    59.13: 0.227 | 62.94: 1.755 | 66.92: 2.214 | 68.96: 2.379 | 71.05: 2.519 | 75.36: 2.733 | 79.83: 2.905
FCC-Cr-Ti-4    54.07: 0.085 | 57.56: 1.115 | 61.20: 0.001 | 63.07: 2.058 | 64.98: 2.262 | 68.92: 2.567 | 73.01: 2.808
BCC-Hf-Ti-2    33.79: 0.001 | 35.97: 0.000 | 38.24: 0.002 | 39.41: 0.001 | 40.60: 0.004 | 43.06: 0.817 | 45.62: 0.956
BCC-Ti-Zr-2    34.37: 0.000 | 36.59: 0.001 | 38.90: 0.000 | 40.09: 0.001 | 41.30: 0.001 | 43.81: 0.676 | 46.41: 0.886
BCC-Ti-Ti-2    29.52: 0.000 | 31.43: 0.000 | 33.41: 0.000 | 34.44: 0.000 | 35.48: 0.001 | 37.63: 0.006 | 39.86: 0.734
BCC-Cr-Ta-2    25.57: 0.000 | 27.22: 0.000 | 28.93: 0.001 | 29.82: 0.009 | 30.72: 0.001 | 32.59: 0.006 | 34.52: 0.363
```

**怎么读这张表。** 六条曲线分两类：

- `BCC-Hf-Ti-2` / `BCC-Ti-Ti-2` / `BCC-Ti-Zr-2`：磁矩只在**网格最外端**突然出现。
  `BCC-Hf-Ti-2` 与 `BCC-Ti-Zr-2` 是最外两个体积（0.82/0.96 与 0.68/0.89 μB），
  `BCC-Ti-Ti-2` 只有最大的那一个（0.73 μB，前一格 0.006）。五个较小体积全是
  0.000–0.009。这是典型的"体积驱动 Stoner 失稳"形态：不是 SCF 没收敛，
  而是这一串体积里磁态只在体积足够大时才出现。
  **三个的 G(T) 取值体积本身都是磁性的**（0.68–0.82 μB）；其中 `BCC-Ti-Ti-2` 的
  峰值体积就是 T=1000 K 的 G(T) 取值点，另两个的 G(T) 体积是次大体积（vol6），
  峰值在最大的 vol7。这三个正是无 Cr 子集里唯一的 3 个 (c)。
- `FCC-Cr-Ta-4` / `FCC-Cr-Ti-4`：**从最小体积起就已经是磁性的**（0.227 / 0.085 μB），
  到最大体积 2.905 / 2.808 μB，中间没有真正的非磁窗口（`FCC-Cr-Ti-4` 的 vol3 有个
  0.001 的塌陷，属 SCF 分支跳跃，见其非单调）。它们被判 nonmagnetic 不是因为体积效应，
  而是因为**平衡胞那次 SCF 落在了非磁解**——这是 §1.1 的 k 网格/胞尺寸分歧证据。
- `BCC-Cr-Ta-2`：只有最外一个体积 0.363，中间 ≤0.009，且 G(T) 体积上只有 0.009 μB。
  **它的翻案价值最低**：QHA 用不到那个体积。

### 3.2 峰值 ≥ 0.2 μB 的全部 20 个端基（含本来就磁性判对的）

| 端基 | 归档 kind（平衡胞） | 平衡胞 max\|m\| | 全体积峰值 | 峰值 V/V0 | G(T) 体积 max\|m\| |
|---|---|---|---|---|---|
| `FCC-Cr-Hf-4` | ferromagnetic | 0.805 | 3.307 | 1.157 | 2.999 |
| `FCC-Cr-Nb-4` | ferromagnetic | 0.728 | 3.096 | 1.156 | 2.783 |
| `FCC-Cr-Ta-4` | nonmagnetic | 0.002 | 2.905 | 1.165 | 2.519 |
| `FCC-Cr-Al-4` | ferromagnetic | 0.648 | 2.853 | 1.158 | 2.565 |
| `FCC-Zr-Cr-4` | ferromagnetic | 1.545 | 2.810 | 1.166 | 2.189 |
| `FCC-Cr-Ti-4` | nonmagnetic | 0.000 | 2.808 | 1.158 | 2.262 |
| `BCC-Al-Cr-2` | ferromagnetic | 1.288 | 2.721 | 1.159 | 2.565 |
| `FCC-Hf-Cr-4` | ferromagnetic | 0.773 | 2.445 | 1.147 | 2.161 |
| `FCC-Nb-Cr-4` | ferromagnetic | 0.471 | 2.261 | 1.160 | 1.452 |
| `BCC-Cr-Zr-2` | ferromagnetic | 1.039 | 2.244 | 1.156 | 1.946 |
| `FCC-Ta-Cr-4` | ferromagnetic | 0.437 | 2.178 | 1.159 | 0.684 |
| `BCC-Cr-Hf-2` | ferromagnetic | 0.941 | 2.071 | 1.158 | 1.840 |
| `BCC-Cr-Cr-2` | antiferromagnetic | 1.134 | 2.060 | 1.158 | 1.332 |
| `SER-Cr-1` | antiferromagnetic | 1.134 | 2.060 | 1.158 | 1.332 |
| `BCC-Cr-Ti-2` | ferromagnetic | 0.758 | 2.058 | 1.158 | 1.661 |
| `FCC-Ti-Cr-4` | ferromagnetic | 0.338 | 1.146 | 1.157 | 0.502 |
| `BCC-Hf-Ti-2` | nonmagnetic | 0.000 | 0.956 | 1.157 | 0.817 |
| `BCC-Ti-Zr-2` | nonmagnetic | 0.000 | 0.886 | 1.158 | 0.676 |
| `BCC-Ti-Ti-2` | nonmagnetic | 0.000 | 0.734 | 1.157 | 0.734 |
| `BCC-Cr-Ta-2` | nonmagnetic | 0.000 | 0.363 | 1.157 | 0.009 |

规律：**这 20 个的峰值全部出现在最大采样体积**（V/V0 = 1.147–1.166）。
这符合"体积越大、Stoner 判据越容易满足"的预期，也说明平衡胞判据不是随机地漏，
而是**系统性地偏向低压/低体积那一端**。

---

## 4. 对"非 Cr 全非磁"这条结论的影响

### 4.1 翻案的

无 Cr 子集里，**3 个端基**的归档 `kind` 是 `nonmagnetic`，但体积扫描给了非零磁矩：

| 端基 | 峰值 | G(T) 体积上的磁矩 | 结论 |
|---|---|---|---|
| `BCC-Hf-Ti-2` | 0.956 μB | 0.817 μB | 不能再说"全非磁" |
| `BCC-Ti-Ti-2` | 0.734 μB | 0.734 μB | 不能再说"全非磁" |
| `BCC-Ti-Zr-2` | 0.886 μB | 0.676 μB | 不能再说"全非磁" |

这三个全是 **BCC 且含 Ti**（Hf-Ti、Ti-Ti、Ti-Zr）。它们的共同点是：
- 平衡胞（2 原子，ISIF=3，NKPTS=120–165）严格非磁；
- 高温 G(T) 站到最大体积上时，phonon 超胞（16 原子，NKPTS=20–35）的 SCF 给出 0.68–0.82 μB；
- 磁矩只在最外体积出现，中间体积全部 <0.01 μB。

所以正确的表述是：**"非 Cr 端基在平衡胞上全部非磁"仍然成立，但"非 Cr 无磁"作为
相的性质不成立**——至少这 3 个在高温、大体积一侧有 0.7 μB 量级的磁矩。

### 4.2 仍然安全的

- 无 Cr 子集里有体积数据的 60 个端基中，除上述 3 个外其余 57 个峰值全部 < 0.2 μB
  （最大 0.008 μB，`BCC-Al-Ti-2`）。
- 36 个非 Cr FCC/L1₂ 组合里有数据的 33 个，峰值最大 0.003 μB（`FCC-Ti-Hf-4`）。
  **FCC 侧完全干净**（另 3 个无数据，见 §5）。
- **无 Cr 的 Al 组合完全干净**：不含 Cr 的 Al 端基峰值 ≤0.008 μB（含 Cr 的
  `FCC-Cr-Al-4` / `BCC-Al-Cr-2` 本来就是强磁，不属于"干净"之列）。
- 全部 SER 单质除 `SER-Cr-1` 外峰值 ≤0.001 μB。

### 4.3 对 §0.3 "18 个非 Cr FCC 缺 screening" 的回答

冻结文档说 "18 个非 Cr FCC 组合的 magnetic-state 缺失，必须先补 VASP"。
本次扫描后（这些端基的 OUTCAR 早就在归档/镜像里，只是没人读过）：

| 状态 | 个数 | 端基 |
|---|---|---|
| 现在就能判：平衡胞 + 全体积都有数据 | 15 | 15 个非 Cr FCC 对（Hf-Zr / Nb-Hf / Nb-Ta / Nb-Ti / Nb-Zr / Ta-Hf / Ta-Nb / Ta-Zr / Ti-Hf / Ti-Nb / Ti-Ta / Ti-Zr / Zr-Hf / Zr-Ta / Zr-Ti） |
| 现在就能判：只有平衡胞，无体积 | 1 | `FCC-Ta-Ti-4` |
| 仍无 analysis，只有 EOS 弛豫 | 1 | `FCC-Cr-Zr-4`（含 Cr，不在 18 个里） |
| **仍然完全无数据，必须先补 VASP** | 2 | `FCC-Hf-Ti-4`, `FCC-Ti-Ti-4` |

那 15 个的峰值：全部 ≤ 0.003 μB。也就是说 **18 个里 16 个现在就能判为非磁**，
只有 2 个（`FCC-Hf-Ti-4`、`FCC-Ti-Ti-4`）真的没有数据。B5070 上这 2 个的作业状态：
`FCC-Hf-Ti` 在排队 (`PD (Resources)`)，`FCC-Ti-T` 在排队 (`PD (Priority)`)，
**都还没开始跑**，所以镜像里不会有 OUTCAR——这与任务 A 是否刷新镜像无关。

---

## 5. 4 个仍然没有 volume_scan 的端基（优雅跳过，不崩）

| 端基 | 有记录？ | 原因 | 差什么 |
|---|---|---|---|
| `FCC-Hf-Ti-4` | 否 | B5070 无任何 run（作业排队中） | 新 VASP |
| `FCC-Ti-Ti-4` | 否 | B5070 无任何 run（作业排队中） | 新 VASP |
| `FCC-Ta-Ti-4` | 是（平衡胞 nonmagnetic） | 只有 EOS 弛豫，DFPT 体积没跑 | 新 VASP |
| `FCC-Cr-Zr-4` | 是（平衡胞 ferromagnetic 0.856） | 只有 EOS 弛豫，无 analysis JSON | 新 VASP |

脚本对这四个的行为：前两个直接报 "without a readable EOS OUTCAR"；
后两个写记录但 `volume_scan.available=false` 并带 `reason`。**四种情况都不会抛异常。**

---

## 6. C3：虚频截断伪影是诊断，不是判据

`scripts/diagnostics/volume_truncation.py` 读 `*-dfpt-qha.json` 已存在的
`free_energies_eV` 和 `mesh_diagnostics`，报告：

- 每个体积的 `n_mesh_imaginary_modes / n_modes`；
- 相邻体积的 `F(T=1000K)` 差（meV/atom）；
- 标记"F 下降 > 20 meV/atom 且虚频数下降"的位置；
- 该端基 T=1000K 的 `equilibrium_volume_angstrom3` 是否跨过这样的不连续。

T=1000 K、门槛 20 meV/atom 时的全池结果：

| 指标 | 数值 |
|---|---|
| 扫到的端基 | 80 |
| 有被标记段的端基 | 31 |
| 其中无 Cr | 22 |
| T=1000K 的平衡体积**由穿段而来**（严格：紧邻其下的那一段被标记） | 7 |
| T=1000K 的平衡体积**在某个标记段之上**（宽松：曲线下方某处有标记段） | 27 |
| T=1000K 的平衡体积**恰好停在标记段之前**（未跨过） | 3 |

**为什么它是诊断而不是判据。** phonopy 对负频模是**丢掉**而不是取虚部，所以 F(V,T)
在虚频数变化的体积处天然有台阶。但：

1. 12×12×12 网格的最低点是插值采样，不是稳定性判据——这正是
   `htvasp.dfpt_qha.qha` 早就写明"网格最小值不作为门"的原因；
2. 它看不见网格没采到的软模；
3. 台阶的存在不等于该端基的 QHA 结论错——只说明**该体积/该温度的绝对 G 不可信**。

所以本诊断的输出只提示"这条 QHA 曲线在该处不可信"，**不自动否决任何端基**。
完整数据：`docs/magnetic-state-全体积-虚频伪影-20261110.json`（逐端基逐体积），
`docs/magnetic-state-全体积-虚频伪影表-20261110.md`（Markdown 表）。

一个与磁态扫描交叉的观察：`BCC-Hf-Ti-2` 的 0.956 μB 恰好出现在
虚频数从 86 骤降到 2 的那一个体积上（F 骤降 −139.8 meV/atom）。
这**不推翻**磁矩读数——磁矩是 OUTCAR 里逐位点的收敛值，与声子无关——
但它说明该端基在这个体积的 QHA 曲线本身也不可信。两条诊断在同一个体积上同时报警，
应当理解为"这个体积的计算需要重做"，而不是"磁矩读数错了"。

---

## 7. 明确边界：这不能替代真正的 spin screening

本次工作**只读已有 OUTCAR**。它回答的是"同一批计算的不同体积里，磁矩是多少"，
**不是**"换一个初始磁矩会不会收敛到能量更低的磁态"。区别是实质性的：

- 没有改变任何 `MAGMOM`；没有新增任何 VASP 计算；
- 平衡胞与 DFPT 体积的 MAGMOM 本来就不同（`4*3.0` vs `32*3.0`），
  而这个差异是流程配方决定的，不是本次引入的；
- 所以：**这 6 个翻案的端基还需要真正的 spin screening（多初始磁矩 + 比较总能）**
  才能确定基态。本次只是把"已知数据里已经写着、但没人读"的磁矩读了出来，
  并把它变成了可机器读的字段。

对 TDB 的含义（不改变现有做法，只是把风险写清楚）：

- `BMAGN` 的来源应当明确**是哪个体积的磁矩**。现在记录里同时有
  `mean_abs_muB`（平衡胞）、`peak_abs_muB_any_volume`（全体积最大）、
  `max_abs_muB_at_gibbs_volume`（G(T) 体积）三个数，下游必须选一个并写明；
- 对 `BCC-Hf-Ti-2` / `BCC-Ti-Ti-2` / `BCC-Ti-Zr-2`，三者差到 0.7 μB 以上，
  **不能再无说明地取单一 `w_magmom` 平均值**；
- 对非 Cr 主线，如果选择不加磁性项，应当至少在文档里注明这三个端基的例外。

---

## 8. 复现

```bash
# 1) 从 B5070 拉全体积 OUTCAR（只拉最新 ok analysis 所属的 run；幂等）
./.conda/bin/python scripts/mirror_volume_outcars.py --cluster B5070 --dry-run
./.conda/bin/python scripts/mirror_volume_outcars.py --cluster B5070

# 2) 全体积磁态扫描（只写 magnetic-state.json，不动任何 VASP 输出）
./.conda/bin/python scripts/extract_magnetic_state.py --all --volume-scan \
    --remote-root data/remote/B5070/data/endpoints --dry-run
./.conda/bin/python scripts/extract_magnetic_state.py --all --volume-scan \
    --remote-root data/remote/B5070/data/endpoints

# 3) 虚频截断伪影诊断（只读）
./.conda/bin/python scripts/diagnostics/volume_truncation.py \
    --json docs/magnetic-state-全体积-虚频伪影-20261110.json \
    --markdown docs/magnetic-state-全体积-虚频伪影表-20261110.md
```

测试：`tests/test_magnetic_state.py`（13 个，含 6 个 volume_scan / 携带语义用例）、
`tests/test_volume_truncation.py`（8 个）；全库 `pytest tests/ -q` 为
568 passed / 6 skipped / 1 既有失败（`tests/test_nscf.py::test_flow_makers`，与本次无关）。

---

## 9. 一句话总结

平衡体积判据漏掉了 **6 个端基**（非 Cr 3 个）。它们的形态不同——3 个 BCC 含 Ti 的
只在 EOS 最大体积才出现磁矩，2 个 FCC 含 Cr 的从最小体积起就是磁性的——但后果一样：
**6 个里有 5 个，高温 G(T) 所选的那个体积本身带 0.68–2.52 μB 的磁矩**。
也就是说现有 TDB 若取平衡胞的 `BMAGN=0`，会在这 5 个端基上漏掉真实的磁矩。
数据一直都在归档里——本次只是把它读全，并写成了可机器读的字段。
