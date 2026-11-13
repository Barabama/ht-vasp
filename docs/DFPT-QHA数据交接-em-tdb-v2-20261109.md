# DFPT-QHA 数据交接报告

**面向**：`em-tdb-v2` 开发方
**日期**：2026-11-09
**数据源**：`/nfs_hdd/2025/gaominliang/ht-vasp`（本地）+ `data/remote/B5070`（B5070 镜像，2026-10-25 快照）

---

## 0. 三句话摘要

> ### ⚠ 2026-11-13 更新：池已 84/84 完成
>
> 本文写于 2026-11-09，当时的数字（76 有结果 / 8 缺）已过时。**当前是 84/84，0 缺**：
> `harmonic_QHA_applicable` **30**、`finite_q_soft_mode` **42**、`numerical_unresolved` 6、
> `gamma_soft_mode` 3、`incommensurate_soft_mode_suspected` 3、`NO_RESULT` **0**。
> 详见 [`DFPT-QHA池完成-20261113.md`](DFPT-QHA池完成-20261113.md)。
> **本文的 schema、单位与三个数值陷阱（§2–§3）仍然有效**，只有数量变了。

1. **84 端基池里 76 个有可用结果**（**已过时，见上方更新**），8 个完全没有。判定分布：`harmonic_QHA_applicable` 29、`finite_q_soft_mode` 37、`numerical_unresolved` 6、`gamma_soft_mode` 3、`incommensurate_soft_mode_suspected` 1。
2. **磁盘上的所有归档文件都还是旧格式**（`gibbs_eV` 用普通名）。本日新增的"非谐端基改用 `*_conditional`"规则只在代码里生效，**尚未重跑任何端基**。下游今天读到的一定是普通名——但**不能依赖普通名等于"可用"**。
3. **最大陷阱不是字段缺失，是能量基准**：`free_energies_eV` 是**相对值**（相对静态能量），`gibbs_eV` 是**绝对值**。两者不同源，混用会直接算错。

---

## 1. 数据在磁盘上长什么样

```
data/endpoints/<NAME>/dfpt-qhaflow/runs/<RUN_ID>/
    <NAME>-dfpt-qha.json          ← 主结果（本文档的主对象）
    <NAME>-dfpt-qha-vt.json       ← 连续 EOS 后处理（52/76 有；仅 --refit-vt 跑过才有）
    store.json / store-data.json  ← jobflow store
    1-EOS_equilibrium_relaxation/ ← 弛豫几何（CONTCAR.gz / OUTCAR.gz / INCAR.gz）
    1-DFPT_volume_1/7/ … 7-DFPT_volume_7/7/   ← 逐体积 VASP 输出
```

同一端基可能有**多个 run**（重跑留下的）。取权威 run 的规则：

1. 优先 `ok: true`
2. 多个 `ok: true` 时优先有 `qha_applicability` 的（新 schema）
3. 仍并列则取 `stat` mtime 最新

⚠️ **已知歧义**：`BCC-Ta-Ta-2` 有两个 `ok: true` 的 run。

| run id | 体积数 | `qha_applicability` | 说明 |
|---|---:|---|---|
| `dfpt-qha-1c5892fc7f4e68d93369` | **7** | `harmonic_QHA_applicable` | **权威**（默认 6 帧 + 平衡点） |
| `dfpt-qha-e868d18e1a078ea6152c` | 5 | 缺失 | 历史，`--frames 4` 显式指定 |

两者 EOS 几乎相同（V0 36.6706 vs 36.6693 Å³，B0 193.90 vs 193.89 GPa）。**下游应取前者。**

---

## 2. Schema 现状

### 2.1 只有两种签名

对全部 78 个 `ok: true` 文件做字段级扫描：

| 签名 | 文件数 | 代表 |
|---|---:|---|
| `schema_version=v1` + 有 `qha_applicability` + 普通名 + `n_validated=7` | **77** | `FCC-Nb-Hf-4` |
| `schema_version=v1` + **无** `qha_applicability` + 普通名 + `n_validated=5` | **1** | `BCC-Ta-Ta-2`（旧 run） |

**`schema_version` 全是 `htvasp-dfpt-qha-analysis/v1`**——它没有随字段变化而升级。**不能用它判别新旧**，要检查 `qha_applicability` 是否存在。

### 2.2 字段清单（26 个顶层键）

```
ok                     bool          结果有效性
schema_version         str           "htvasp-dfpt-qha-analysis/v1"
temperatures           list[N_T]     K，通常 0,100,…,1000（11 点）
volumes                list[N_V]     Å³/cell；通常 7 点
static_energies_eV     list[N_V]     eV/cell，绝对能量
free_energies_eV       list[N_V][N_T] eV/cell，**相对值**（见 §3）
gibbs_eV               list[N_T]     eV/cell，**绝对值**
equilibrium_volume_angstrom3 list[N_T] Å³/cell（阶梯状 argmin）
eos                    dict          E0_eV / V0_angstrom3 / B0_GPa / B0prime
v0_inside_sampled_window bool        V0 是否在采样窗内
warnings               list[str]
pressure_gpa           float
n_atoms_cell           int           **2 或 4**（见 §3.3）
rejected_volume_indices list[int]
n_validated / n_requested int
qha_applicability      str           **缺失时按 finite_q 处理（保守）**
non_harmonic_volume_indices list[int]
volume_stability       list[{index,status}]
dynamically_unstable_conditional bool
mesh_diagnostics       list[N_V]     dense mesh 最小频率与负模计数
units                  dict          单位声明
```

**不一致字段**（77/78 出现，即 `BCC-Ta-Ta-2` 缺）：
`qha_applicability`、`non_harmonic_volume_indices`、`volume_stability`、`mesh_diagnostics`、`dynamically_unstable_conditional`

### 2.3 本日新增的 `*_conditional` 规则（尚未落地到数据）

从 2026-11-09 起，`analyze_dfpt_qha` 的行为改为：

| `qha_applicability` | 字段 |
|---|---|
| `harmonic_QHA_applicable` | `free_energies_eV` / `gibbs_eV`（不变） |
| **其它任何值** | `free_energies_eV_conditional` / `gibbs_eV_conditional` + `conditional_reason` |

**磁盘上没有任何文件是这种格式**——全部是改动之前的。所以：

> **下游必须写成同时支持两种拼写**。只读普通名会在未来重跑后 `KeyError`；只读 `_conditional` 现在会全部 `KeyError`。

这**是刻意的**：普通名缺失时 `KeyError` 比静默拟合一条截断的简谐曲线安全。

---

## 3. 三个必须知道的数值契约

### 3.1 `free_energies_eV` 是相对值，`gibbs_eV` 是绝对值

实测（`BCC-Al-Cr-2`，全池 78 个文件一致）：

```
static_energies_eV = [-13.1766, -13.3654, -13.4530, -13.4626, ...]   ← 绝对值
free_energies_eV[:,0] = [ 0.1123,  0.1050,  0.0960,  0.0917, ...]   ← 相对值！
gibbs_eV[0] = -13.3709                                              ← 绝对值
```

`free_energies_eV` 是 F − E_static（只含振动贡献：ZPE + 热项），量级 ~0.01–0.1 eV/cell。`gibbs_eV` 是 E_static + 振动项的绝对能量。

**后果**：若你把 `free_energies_eV` 当成绝对能量去做参考态对齐，会得到完全错误的结果。若你只想要振动自由能，`free_energies_eV` 正是对的。

### 3.2 单位是 per cell，不是 per atom

`units` 字段明确写 `eV per cell`。转 per atom 要除以 `n_atoms_cell`。

### 3.3 `n_atoms_cell` 不是常数：2 或 4

| 结构类 | `n_atoms_cell` |
|---|---|
| BCC | 2 |
| FCC | 4 |
| **SER** | **2，但 `SER-Al-1` 是 4** |

`SER-Al-1` 的 `V0 = 65.91 Å³`（其他 SER 约 23–47 Å³）。Al 是 fcc，原胞 1 原子、配方胞 4 原子。

**不要假设"同一结构类的端基 n_atoms_cell 相同"**——直接读字段。

---

## 4. 质量分层：哪个能用

| `qha_applicability` | 数量 | 含义 | 下游建议 |
|---|---:|---|---|
| `harmonic_QHA_applicable` | **29** | 无非公度 q 有虚频 | **可进入 production TDB** |
| `finite_q_soft_mode` | 37 | 公度 q 点有虚频 | 条件产物，**禁止无标注使用** |
| `gamma_soft_mode` | 3 | Γ 光学支虚频 | 同上 |
| `incommensurate_soft_mode_suspected` | 1 | mesh 最小值可疑 | 同上 |
| `numerical_unresolved` | 6 | 结构检查失败 | **不可用** |

### 为什么非谐端基的 G(T) 是"条件产物"

phonopy 的 `run_thermal_properties()` 默认 `pretend_real=False`、`cutoff=0`，**静默跳过所有负频**（`thermal_properties.py:228-257`，积分条件 `freq > cutoff`）。

所以产出的是一条**截断了虚频的简谐自由能**。它与真实非谐自由能的差：
- **方向未定**——虚频没有稳定的谐振子配分函数，无法判断省略是偏高还是偏低
- **量级可观**——实测负模比例：11–26%（`BCC-Al-Nb-2` 38–85/336，`BCC-Ti-Ti-2` 43–54/204）

`num_modes > num_integrated_modes` 只说明"有模没进热求和"，**不是**稳定性证据。

### 实测残差（`-vt.json` 的 `checks.max_residual_meV_per_atom`）

| 端基 | 判定 | BM3 最大残差 meV/atom |
|---|---|---:|
| `FCC-Al-Al-4` | harmonic | **0.575** |
| `BCC-Al-Cr-2` | harmonic | 2.058 |
| `BCC-Al-Nb-2` | finite_q | 5.812 |
| `FCC-Zr-Nb-4` | finite_q | 8.012 |
| **`BCC-Ti-Ti-2`** | finite_q | **20.608** |

全样本区间（52 个有 `-vt.json` 的端基）：harmonic 0.244–5.213，finite_q 0.815–45.592。**注意区间重叠**——残差不能单独作为判据。

`BCC-Ti-Ti-2` 还出现**负体模量**：`bulk_modulus_GPa` 从 107.71 降到 **−21.25 GPa**（1000 K）。这是硬排除信号。

---

## 5. 参考态：绝对值不能直接进 TDB

**无论如何对齐，`gibbs_eV` 的绝对值都不能直接当 TDB 参数。**

必须做：

```
G_TDB(endo) = G_DFT(endo) − Σ a_i · G_DFT(SER_i) + Σ a_i · G_TDB_SER_i
```

不做这一步，DFT 的相干能会原样灌进 TDB，量级 ~数百 kJ/mol。

参考：`em-tdb/docs/unary-ser-qha-reference-alignment-v1.md`（旧库文档；`em-tdb-v2` 需要有等价契约）。

---

## 6. 推荐的下游读取顺序

```python
doc = json.load(run_dir / f"{name}-dfpt-qha.json")

# 1) 有效性
if not doc.get("ok"): skip()

# 2) 适用性——缺失时保守按非谐处理
app = doc.get("qha_applicability", "unknown")
if app != "harmonic_QHA_applicable":
    log.warning(f"{name}: conditional product ({app}), excluded from production TDB")
    skip()   # 或读 *_conditional 仅供诊断

# 3) 曲线：两种拼写都要支持
F = doc.get("free_energies_eV") or doc.get("free_energies_eV_conditional")
G = doc.get("gibbs_eV") or doc.get("gibbs_eV_conditional")

# 4) 单位
assert "per cell" in doc["units"]["gibbs_eV"]
per_atom = [g / doc["n_atoms_cell"] for g in G]

# 5) 参考态对齐（§5）
```

**第 2 步是唯一的防线。** 目前生产端不会替你挡——非谐端基的数值照样写出来了。

---

## 7. 代表性端基（下游开发用）

八例，覆盖五种判定 + 三种结构性边界。**质量差的与质量好的等重**——边界用例才是开发期真正要防的。

| # | 端基 | 判定 | 体积 | cell | BM3 残差 | 练的是什么 |
|---:|---|---|---:|---:|---:|---|
| 1 | `FCC-Al-Al-4` | harmonic | 7 | 4 | **0.575** | 最干净的正样例；A=A 型（结构同元素），对照用 |
| 2 | `BCC-Al-Cr-2` | harmonic | 7 | 2 | 2.058 | 第二个正样例，**同时有 `tb2j.json`**，可练 QHA+磁性联合消费 |
| 3 | `BCC-Al-Nb-2` | finite_q | 7 | 2 | 5.812 | 非谐下界（7 体积全部非谐，负模 38–85/336） |
| 4 | `BCC-Ti-Ti-2` | finite_q | 7 | 2 | **20.608** | **病态**：`bulk_modulus_GPa` 1000 K 为 **−21.25**，负模 21–26% |
| 5 | `BCC-Nb-Ti-2` | numerical_unresolved | 7 | 2 | **34.213** | 结构检查失败的硬排除；验证下游 `skip` 路径 |
| 6 | `FCC-Ta-Hf-4` | incommensurate_soft_mode_suspected | 7 | 4 | — | **无 `-vt.json`**（演练缺文件分支）；非公度软模 |
| 7 | `BCC-Ta-Ta-2` | harmonic（**双 run**） | **5 / 7** | 2 | 0.696 | **旧 schema**：一个 run 无 `qha_applicability`、只有 5 体积，练"选对 run" |
| 8 | `FCC-Cr-Hf-4` | finite_q | 7 | 4 | — | 4 原子 cell；镜像树 + **有 `tb2j.json`**，练双树寻址 |

**全路径**：

```
1  data/endpoints/FCC-Al-Al-4/dfpt-qhaflow/runs/dfpt-qha-9a2e534b8085fe10ed70/FCC-Al-Al-4-dfpt-qha.json
   （同名 -vt.json 同目录；镜像树亦有一份，内容一致）
2  data/endpoints/BCC-Al-Cr-2/dfpt-qhaflow/runs/dfpt-qha-232cdcffaa76b4225e77/BCC-Al-Cr-2-dfpt-qha.json
   data/endpoints/BCC-Al-Cr-2/tb2jflow/runs/w90np-20261102T084446Z-497188c0d8/BCC-Al-Cr-2-tb2j.json
3  data/endpoints/BCC-Al-Nb-2/dfpt-qhaflow/runs/dfpt-qha-7047825a4a372e085c8b/BCC-Al-Nb-2-dfpt-qha.json
4  data/remote/B5070/data/endpoints/BCC-Ti-Ti-2/dfpt-qhaflow/runs/dfpt-qha-e484c487a30aed2c5854/BCC-Ti-Ti-2-dfpt-qha.json
   （同目录 -vt.json 里有负数 bulk_modulus_GPa）
5  data/remote/B5070/data/endpoints/BCC-Nb-Ti-2/dfpt-qhaflow/runs/dfpt-qha-af9b2a1174cd66781c2b/BCC-Nb-Ti-2-dfpt-qha.json
6  data/endpoints/FCC-Ta-Hf-4/dfpt-qhaflow/runs/dfpt-qha-20261101T123536Z-0e27f7c886/FCC-Ta-Hf-4-dfpt-qha.json
7  data/endpoints/BCC-Ta-Ta-2/dfpt-qhaflow/runs/dfpt-qha-1c5892fc7f4e68d93369/BCC-Ta-Ta-2-dfpt-qha.json   ← 权威（7 体积）
   data/endpoints/BCC-Ta-Ta-2/dfpt-qhaflow/runs/dfpt-qha-e868d18e1a078ea6152c/BCC-Ta-Ta-2-dfpt-qha.json   ← 旧（5 体积，无 applicability）
8  data/remote/B5070/data/endpoints/FCC-Cr-Hf-4/dfpt-qhaflow/runs/dfpt-qha-91c7257353750f1e5800/FCC-Cr-Hf-4-dfpt-qha.json
```

**建议下游按此顺序接**：先 1、2 打通 happy path；再 3 加标签门；再 4、5 验证排除逻辑；最后 6、7、8 补边界（缺文件、双 run、双树）。

**未覆盖**：`gamma_soft_mode`（3 个）与 `numerical_unresolved` 的完整 6 个未单列。若要补，`FCC-Al-Cr-4`（gamma）与 `FCC-Cr-Nb-4`（unresolved，本地+镜像都有）可加。

---

## 8. 已知阻塞与兼容性风险清单

| # | 风险 | 影响 |
|---|---|---|
| 1 | 归档全用普通名，代码新规则用 `_conditional` | 重跑后下游 `KeyError`——**必须支持双拼写** |
| 2 | `free_energies_eV` 相对 / `gibbs_eV` 绝对 | 混用直接算错 |
| 3 | `n_atoms_cell` 2 或 4（`SER-Al-1` 特例） | 假设同结构类一致会差 4 倍 |
| 4 | `schema_version` 不随字段变化升级 | 不能用它判别新旧，要查 `qha_applicability` |
| 5 | `BCC-Ta-Ta-2` 双 `ok=true` run | 取错 run 得到 5 体积旧结果 |
| 6 | 非谐端基数值照常写出 | 不检查标签就会污染 TDB |
| 7 | 8 个端基无任何数据 | 池不完整，复合端基可能缺 |
| 8 | `-vt.json` 只有 **52/76** | 24 个端基无连续 EOS，需自行 `--refit-vt` |
| 9 | 磁态侧车不完整 | `magnetic-state.json` 62、`tb2j-recipe.json` 13、`tb2j.json` 17，**无一端基三者齐全** |

---

## 9. 完整清点（全部 84 个）

| 项 | 数 |
|---|---:|
| 池中端基 | 84 |
| 有 `ok: true` 结果 | **76** |
| 无任何结果（B5070 队列中或刚完成） | **8** |
| 有多个 `ok: true` run | 1（`BCC-Ta-Ta-2`） |
| 有 `ok: false` 历史 run | 2（`BCC-Al-Ta-2`、`BCC-Nb-Nb-2`——均有成功 run，不影响） |
| 有 `-vt.json` | 52 |
| 有 `magnetic-state.json` | 62 |
| 有 `tb2j-recipe.json` | 13（13 个端基） |
| 有 `tb2j.json` | 13 个端基（17 个文件，含重复 run） |
| **三者齐全（magnetic + recipe + tb2j）** | **12** |

无结果的 8 个：`FCC-Cr-Zr-4`、`FCC-Hf-Ti-4`、`FCC-Nb-Ti-4`、`FCC-Ta-Ti-4`、`FCC-Ti-Hf-4`、`FCC-Ti-Nb-4`、`FCC-Ti-Ti-4`、`FCC-Zr-Ti-4`（全部为 FCC L1₂ 异元素，B5070 上重跑中）。

### 磁性 × QHA 的交叉（下游做复合端基必看）

12 个端基同时具备 `magnetic-state` + `tb2j-recipe` + `tb2j.json`：

| 端基 | QHA 判定 | 可否同时用于 QHA + 磁性 |
|---|---|---|
| `BCC-Al-Cr-2` | `harmonic_QHA_applicable` | ✅ |
| `BCC-Cr-Cr-2` | `harmonic_QHA_applicable` | ✅ |
| `BCC-Cr-Hf-2` | `harmonic_QHA_applicable` | ✅ |
| `BCC-Cr-Ti-2` | `harmonic_QHA_applicable` | ✅ |
| `BCC-Cr-Zr-2` | `harmonic_QHA_applicable` | ✅ |
| `FCC-Cr-Al-4` | `harmonic_QHA_applicable` | ✅ |
| `FCC-Cr-Hf-4` | `finite_q_soft_mode` | ❌ 条件产物 |
| `FCC-Hf-Cr-4` | `gamma_soft_mode` | ❌ |
| `FCC-Zr-Cr-4` | `gamma_soft_mode` | ❌ |
| `FCC-Cr-Nb-4` | `numerical_unresolved` | ❌ |
| `FCC-Nb-Cr-4` | `numerical_unresolved` | ❌ |
| `FCC-Ta-Cr-4` | `numerical_unresolved` | ❌ |

**只有 6 个端基可以同时进 QHA 与磁性 TDB。** 其余 6 个是 Cr-过渡金属端基，QHA 侧因软模或结构失败被排除——恰好都是重元素（Nb/Ta/Hf/Zr）与 Cr 的组合，这本身是个物理信号（重元素+Cr 的 L1₂ 结构不稳）。

### 镜像树的两处修正（子代理核实）

- 镜像实为 **2026-10-31** 快照（此前记为 10-25），200 个文件 SHA-256 逐一校验通过，无镜像独有内容。
- 镜像缺 `CONTCAR`/`POSCAR`/`CHGCAR` 的 35 个端基，**在 B5070 实时树上有**——是镜像脚本只挑了 2 个文件，不是数据缺失。需要几何时从实时拉，不用重跑。
- `FCC-Al-Al-4` 是唯一双树重复端基，两份内容有 **0.019 meV** 的数值差异（非确定性路径），`source_json_sha256` 不同。做哈希溯源时**指定本地树**。

## 10. 未确认事项

1. `em-tdb-v2` 是否已有 QHA 消费路径——**按用户指示未查**
2. 8 个无数据端基的最终完成时间（B5070 队列中）
3. 非谐端基的真实非谐自由能修正量——现有字段不足以反推
4. `-vt.json` 中 `qha_applicability` 的写入时机是否覆盖所有后续重跑
