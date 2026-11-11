# VASP wiki 核对心得：`ISYM`/`MAGMOM` 与我们的 W90 分配缺陷

日期：2026-11-09
来源：`~/.claude/skills/vasp-skills/references/vasp-wiki/incar_tags.json`
（540 个 INCAR 标签的官方 VASP wiki 快照，1.6 MB，可直接 grep/json 查询）
适用：`ht-vasp` 的 TB2J/W90 线，`em-tdb` 的磁性参数线，`sof-ace` 的 SQS 磁态问题

---

## 0. 结论：这份快照价值很大，值得成为常规查询工具

`vasp-skills` 的 8 个 `.md` 参考文件只有 700 行，覆盖 relax/static/DOS/bands 四个基础 stage，
**对 DFPT-QHA / TB2J / SQS / TDB 这条线几乎没有内容**。但它附带的
`references/vasp-wiki/incar_tags.json`（540 个标签）和 `how_to.json`（官方 how-to）是完整的
VASP 官方文档，**解释了我们反复遇到却一直归因为"wannier90 太敏感"的一个真问题**。

这份文档记录三条直接命中我们流程的发现。

---

## 1. 核心发现：`ISYM=0` 会主动取消对称性简并

### 官方原文（`ISYM` 标签）

> For `ISYM`=0, VASP does not use symmetry, but it will assume that Ψ_k = Ψ*_{-k} and reduces
> the sampling of the Brillouin zone accordingly. **This value should be set for molecular
> dynamics, i.e. `IBRION`=0.**

> For `ISYM`=-1 the use of symmetry is switched off completely.

> The program symmetrizes automatically:
> - The total charge density according to the determined space group
> - **The forces on the ions according to the determined space group**
> - The stress tensor according to the determined space group

### 为什么这解释我们的问题

我们的 W90 SCF 全部用 `ISYM = 0`（`main_w90.py` 的 `GLOBAL_INCAR`）。后果链条：

1. `ISYM=0` → **VASP 不做电荷密度对称化，也不做力的对称化**
2. 于是等价位点上数值上完全相同的磁矩，会在 SCF 过程中**自由地分岔**
3. wannier90 拿到的 `CHGCAR`/波函数在三个等价 Cr 上已经不等价
4. Wannier 函数按各自的局域环境展开 → `w_magmom` 在等价位点上不等
5. TB2J 用这些 Wannier 函数算 J → 位点归属错乱

### 实测证据

离线审计 13 个归档 run 的"等价位点磁矩 spread"：

| 端基 | VASP 三个等价 Cr | W90 三个等价 Cr | spread |
|---|---|---|---:|
| FCC-Ta-Cr-4 | 0.559, 0.559, 0.559 | 0.064, 1.140, 0.524 | **1.076** |
| FCC-Zr-Cr-4 | 2.016, 2.015, 2.016 | 1.502, 2.131, 2.077 | 0.629 |
| FCC-Hf-Cr-4 | 0.911, 0.908, 0.909 | 1.149, 1.124, 1.572 | 0.447 |
| FCC-Cr-Zr-4 | −0.087 ×3 | +0.006, −0.152, +0.014 | 0.166 |
| FCC-Cr-Al-4 | −0.030 ×3 | 0.022, 0.031, 0.022 | 0.009 ✓ |
| BCC-Al-Cr-2 | Cr 2.56 / Al −0.041 | 9/9 分配 | 0 ✓ |

**VASP 侧 13/13 全部对称**（组内差 ≤0.003 μB），W90 侧 5 个破缺。
所以破缺不是 VASP 的 SCF 造成的，而是 `ISYM=0` 让等价位点在**后续的 Wannier 化**中没有被约束。

### 但 `ISYM=0` 是我们有意选的，不能简单改成 2

`htvasp/workflows/tb2j.py` 里的注释（仍然正确）：

> wannier90 requires the full-BZ k-point grid, so `ISYM=0` (no symmetry reduction;
> the SCF uses all 8x8x8 k-points). `ISYM=1` would compress the mesh (~50 vs 512 k-points),
> which is harmful for wannier90 and, on high-symmetry structures (e.g. BCC Fe), triggers the
> VASP internal error `mkpoints_change.F:794: number of G-vector changed in star ...` that
> corrupts vasprun.xml and aborts the flow.

**这是一个真实的、必须保留的约束。** 但 wiki 给了第三条路：

> For `ISYM`=2 a more efficient, memory conserving symmetrization of the charge density is used

`ISYM=2` 保留对称化，同时（相比 1）内存更省。需要实测：`ISYM=2` 是否也会压缩 k 网格、
是否触发 `mkpoints_change` 错误、是否仍给出完整 BZ。

**这是下一步最该做的单点实验。**

---

## 2. `MAGMOM` 会降低对称性——而我们一直在用它给错误的位点赋值

### 官方原文

> `MAGMOM` specifies (i) the initial on-site magnetic moment for each atom, and
> **(ii) lowers the symmetry of the system** (as of VASP.4.4.4).
>
> **If the `MAGMOM` line breaks a symmetry of the crystal, the corresponding symmetry operation
> is removed and not applied** during the symmetrization of, e.g., charges and forces.

> Finally, it is checked whether `MAGMOM` breaks the symmetry. Correspondingly the magnetic
> symmetry group is determined.

### 为什么这解释 BCC 的错配

`BCC-Cr-Hf-2` 归档 run 的 INCAR 是 `MAGMOM = 1*0.0 1*3.0`，POSCAR 物种顺序是 `Hf Cr`。
按位点展开 = **Hf 得 0.0，Cr 得 3.0**。

但 `Hf` 和 `Cr` 在 B2 里分别是 1b 和 1a，本来就不同元素，所以"对称性降低"在这不构成问题。
**问题在于：我们以为按元素给值，实际是按位点给值，而且位点顺序随 POSCAR 变。**

`main_w90.py` 旧版抄的 `{"Al": 0.0, "Cr": 3.0, "Hf": 0.0, ...}` 经 pymatgen 按元素展开，
这与 recipe 的 `initial_moments = "1*3.0 1*1.0"`（按源 OUTCAR 的 POTCAR 顺序）是**两套语义**。
这就是 2026-11-02 `BCC-Cr-Cr-2` 塌缩到 0.001 μB 的机制：
`1*3.0 1*-3.0`（AFM）被元素字典压成 `2*3.0`（FM）。

### 已修

`htvasp/tb2j/magmom_source.py` + `per_site_moments()` 的顺序校验。
2026-11-09 重跑三个 BCC 端基，MAGMOM 与 recipe 一致：

| 端基 | POSCAR 顺序 | INCAR MAGMOM |
|---|---|---|
| BCC-Cr-Hf-2 | Cr, Hf | `1*3.0 1*1.0` ✓ |
| BCC-Cr-Ti-2 | Cr, Ti | `2*3.0` ✓（recipe 原文） |
| BCC-Cr-Zr-2 | Cr, Zr | `1*3.0 1*1.0` ✓ |

### wiki 还给了一个我们没做但应该做的

> **Tip**: To converge to the magnetic ground state, we recommend setting the magnetic moments
> **slightly larger than the expected values**, e.g., using the experimental magnetic moment
> multiplied by 1.2-1.5.

> **Important**: The final magnetic state **strongly depends on the initial values for `MAGMOM`**.
> This is true **even if no symmetry is used (`ISYM`=-1)**, because of the many local minima that
> most exchange-correlation functionals have within spin-density-functional theory.

"即使 `ISYM=-1` 也强烈依赖初值"——这正是我们 `BCC-Cr-Cr-2` 的经验（FM 起手到不了 AFM 解）。

**建议**：`MAGMOM_BY_ELEMENT` 的 Cr=3.0 是"起始值"，不是"预期值"。
对需要到达磁性基态的端基，可以按 wiki 建议试 1.2×（如 3.6）。这需要在
`spin-screen` 或 recipe 里做成一个可选的 `start_scale` 参数。

### 还有：`I_CONSTRAINED_M` / `M_CONSTR` / `LAMBDA`

> VASP offers the possibility to add a **penalty** contribution to the total energy that drives
> the local magnetic moment (integral of the magnetization in a site centered sphere of radius
> `RWIGS`) into a direction given by the `M_CONSTR` tag.
> `I_CONSTRAINED_M`=1: constrain the **direction**; =2: constrain **direction and magnitude**.

这直接对应我们在 SQS 问题上遇到的"无法表达 AFM / 无法约束磁序"。
**如果 SQS 需要强制某个磁序，`I_CONSTRAINED_M` 比"猜 MAGMOM"可靠得多**——
它是能量惩罚项，能真正把磁矩驱动到目标方向，而不依赖初值恰好落在正确吸引域。

代价：`RWIGS` 必须设置（约束作用在 `RWIGS` 球内的积分磁矩上）。

---

## 3. Wannier90 接口的几个官方澄清

### `NUM_WANN` 与 `wannier90.win` 的 `num_wann` 谁说了算

> Since VASP 6.2.0, `NUM_WANN` also determines the number of Wannier orbitals to be used with
> wannier90. **Note that the `num_wann` value written to the `wannier90.win` file is always the
> value of `NUM_WANN` known by vasp.**

我们目前是**两边都写**（INCAR 的 `NUM_WANN` + `WANNIER90_WIN` 里的 `num_wann`）。
按这条，VASP 会用 INCAR 的值覆盖 win 里的。若两者不一致，**我们以为生效的是 win，
实际生效的是 INCAR**——这正是 `get_num_wann` 与 win 字符串必须同源的官方依据。

### `LWRITE_MMN_AMN`：library 模式默认不写 mmn/amn

> When running WANNIER90 in library mode (`LWANNIER90_RUN=.TRUE.`), the `wannier90.mmn` and
> `wannier90.amn` files are **not** written. ... If you want these files to be written anyway,
> for instance, to be able to run WANNIER90 standalone later on, set `LWRITE_MMN_AMN=.TRUE.`

我们已经在 `W90_INCAR_DEFAULTS` 里设了 `LWRITE_MMN_AMN = True`，
这正是离线重放（`scripts/w90/w90replay.py`）能工作的**前提**。
如果没有这一条，归档的 `.mmn/.amn` 根本不会存在，整条离线分析线就无法成立。

---

## 4. 对三个项目的具体建议

### `ht-vasp` / TB2J 线（最高优先级）

| 建议 | 依据 | 代价 |
|---|---|---|
| **试 `ISYM=2` 替代 `ISYM=0`** | wiki: ISYM=2 保留对称化、省内存 | 需验证是否压缩 k 网格、是否触发 `mkpoints_change` |
| **`MAGMOM` 起始值 ×1.2–1.5** | wiki Tip | 低，`magmom.py` 加一个可选 `start_scale` |
| **对 5 个对称破缺端基用 `I_CONSTRAINED_M=1` 重跑** | wiki: 能量惩罚能驱动磁序 | 中，需设 `RWIGS` |

### `sof-ace` / SQS 磁态阻塞

之前我给的建议是"按 Cr–Cr 距离矩阵做二分"，那是**绕路方案**。
wiki 给了正路：**`I_CONSTRAINED_M` + `M_CONSTR`**。它能直接指定每个位点的磁矩方向，
不依赖启发式初猜，而且失败模式可诊断（惩罚能未收敛说明该磁序不可行）。

对 SQS 的 16 原子随机胞，`M_CONSTR` 需要 48 个数字（3×16），可以由二分结果生成。

### `em-tdb` / 磁性 TDB

wiki 的 `MAGMOM` 段没有直接帮助。但 `I_CONSTRAINED_M` 的"扫描磁交换"能力
可以用来**验证**从 TB2J 得到的 J 是否与一个独立的约束计算一致——这对 TDB 里的
`TC`/`BMAGN` 的可追溯性有用。

---

## 5. 我核对时发现的问题（不是 wiki 的错，是我们的）

1. **`ISYM=0` 的选择理由与后果没有记录在一起**。`workflows/tb2j.py` 里写清了"为什么不能
   用 ISYM=1"（k 网格压缩 + `mkpoints_change` 错误），但没有写"ISYM=0 会放弃对称化，
   因此等价位点的 Wannier 化可能破缺"。这两件事应该在同一段注释里。

2. **`MAGMOM` 的"降对称"副作用我们从未考虑**。之前只把它当"初始值"，wiki 明说它还会
   删掉对称操作。如果我们给两个等价 Cr 不同的 MAGMOM（AFM），那**本来就该**降对称；
   但如果是无意中因为位点顺序错配给的，那就是在不知情的情况下破坏了对称性。

3. **`I_CONSTRAINED_M` 我们完全没用过**。对"SCF 收敛到错误磁态"这类问题，
   一直靠"换初值重试"，这是碰运气。罚函数法是确定性的。

---

## 6. 怎么用这份快照

```bash
cd ~/.claude/skills/vasp-skills/references/vasp-wiki

# 查一个标签的完整官方文档
python3 -c "
import json
d = json.load(open('incar_tags.json'))
print(d['ISYM']['default_value'])
print(d['ISYM']['detailed_description'])
"

# 按关键词找标签
python3 -c "
import json
d = json.load(open('incar_tags.json'))
for tag, v in d.items():
    text = str(v)
    if 'symmetri' in text.lower():
        print(tag, ':', v.get('description','')[:100])
"

# how_to.json 是官方 FAQ / 教程
python3 -c "
import json
d = json.load(open('how_to.json'))
print(len(d), 'entries')
"
```

`how_to.json` 里有 60+ 篇官方 how-to（Born 有效电荷、NMR、约束磁矩、SOC 等），
本次只查了 `incar_tags.json`，**how_to 还没系统读过**，那里可能还有更多相关内容。

---

## 7. 我没有确认的

1. `ISYM=2` 在 Wannier90 接口下是否真的可用（**未实测**，这是最重要的待验证项）
2. wiki 快照的日期（文件 mtime 是 2026-06-14），是否有更新的标签
3. `I_CONSTRAINED_M` 与 `LWANNIER90` 同时开启是否有冲突（罚函数会改变波函数，
   可能影响 Wannier 投影）
4. `how_to.json` 的内容没有系统阅读

---

## 8. 追加发现：`LSCDM` —— 一条我们完全没考虑的路线

写完上面几节后我扫了 `how_to.json` 的 78 篇官方 how-to，发现一篇
**"Constructing Wannier orbitals"**，进而查到 `LSCDM` 标签。这**推翻了此前一份
调研报告的判断**。

### 之前的错误结论

2026-11-06 的 Wannier 调研报告称：

> SCDM 可用性，`glm-5.3` 说错。它写"wannier90 v3 已集成 SCDM，可避免初猜敏感性"。
> 我在本机 3.1.0 源码树里 `grep -ril scdm src/` → **0 个文件**；SCDM 只存在于
> `pwscf/v6.*/pw2wannier90.f90`（QE 接口），VASP 接口没有路径。

**这个结论不完整。** 在 **wannier90** 里确实没有 SCDM，但 **VASP 自己实现了**：

> `LSCDM`（默认 `.FALSE.`）：The selected columns of the density matrix (SCDM) method works
> by fitting a unitary matrix `U_mnk` that transforms the basis from Bloch states `|ψ_nk⟩`
> obtained by VASP to a Wannier basis.
> This is done using a **one-shot method** through a singular-value decomposition as proposed
> by **A. Damle and L. Lin**.

配套参数：

| 标签 | 默认值 | 作用 |
|---|---|---|
| `LSCDM` | `.FALSE.` | 开关 |
| `CUTOFF_TYPE` | `erfc` | SVD 前的截断函数类型 |
| `CUTOFF_MU` | `0.8 ×` (NUM_WANN 个轨道占据的费米能) | 截断能量 μ (eV) |
| `CUTOFF_SIGMA` | `0.1` | 展宽 σ (eV) |

### 为什么这对我们是关键

我们的核心困境是：**`Ω_I` 极小化与"每原子 9 个 Wannier 函数"是两个不同目标**，
wannier90 的 disentanglement 可能收敛到物理上错误的子空间（`FCC-Cr-Zr-4` 的
归档解 Ω_I 最低 33.48，却是分配最坏的那个）。

SCDM 的不同之处：

- **one-shot**，不用迭代，**没有"收敛到哪个吸引域"的问题**
- 从**密度矩阵的列**选局域函数，本质上按实空间局域性选，而不是按能量窗
- 论文原话（Damle & Lin, arXiv:1703.06958）说 disentanglement "is a multi-objective
  nonconvex optimization procedure and its solution can depend sensitively on the initial guess"
  ——SCDM 正是为了绕开这个问题提出的

也就是说，**我们花了大量精力在 wannier90 的窗口/混合比上打转，而 VASP 提供了一个
不需要迭代的选择**。它可能直接给出按实空间局域性好坏排序的 Wannier 基。

### 实现代价

- **参数层**：只需在 INCAR 加 `LSCDM = .TRUE.`（+ 可选的 cutoff 三个参数）
- **需要重跑 VASP**：这不是 wannier90 侧的改动，归档的 `mmn/amn/eig` **不能**离线试验
- **不依赖 wannier90 版本**：不需要升级到 v4

### 但有三点必须验证

1. **SCDM 与 `LWANNIER90` 的配合方式**：wiki 说 LOCPROJ 和 SCDM 都产出 `A_mnk` 矩阵，
   但没说明 SCDM 的结果如何进入 `wannier90.win` 的 projections。需要读 VASP 的
   Wannier90 接口文档，或直接小算例实测。
2. **SCDM 是否保证"每原子 9 个"**：SCDM 按密度矩阵选列，选出的局域函数**不一定**
   落在我们期望的每个原子 s+p+d 上。这是我们第二道门的核心，必须测。
3. **与 `NUM_WANN` 的关系**：wiki 说 "`NUM_WANN` also determines the number of Wannier
   orbitals to be used with wannier90"，SCDM 也用它。两者一致即可，但我们 num_wann=9×N
   的设定是否与 SCDM 的自然输出匹配，未知。

### 建议的验证顺序

1. 挑一个**已知可用**的端基（如刚跑通的 `BCC-Cr-Hf-2`）加 `LSCDM = .TRUE.` 重跑
2. 对比 SCDM 与现有 disentanglement 的：轨道分配、`w_magmom` 对称性、J 值
3. 如果 SCDM 在一个端基上更好，再试 5 个对称破缺端基（`FCC-Ta-Cr-4` 等）
4. **成本**：单端基约 1 小时（和现有 W90 步相当）

---

## 9. 修订后的优先级

综合考虑本次核对的所有发现，我修订了建议优先级：

| 优先级 | 事项 | 依据 | 需重跑 VASP |
|---|---|---|---|
| **1** | `LSCDM = .TRUE.` 单端基试跑 | wiki §8，绕开迭代收敛问题 | 是（1 个端基） |
| **2** | `ISYM=2` 替代 `ISYM=0` | wiki §1，恢复对称化 | 是 |
| **3** | `I_CONSTRAINED_M` 强制磁序 | wiki §2，对 SQS 尤其 | 是 |
| 4 | `MAGMOM` ×1.2–1.5 | wiki Tip | 是 |
| 5 | 继续调 wannier90 窗口参数 | 已有的大量实验 | 否（离线） |

**1 和 2 可以合并成一次实验**：`LSCDM=.TRUE.` + `ISYM=2`，一次跑完看两个效果。
