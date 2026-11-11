# SQS 磁态方案审查：bcc 子晶格与 max-cut（2026-11-09）

> 主进程独立完成。原计划派 Fable 子代理审查 TB2J 侧方案，但 API 额度不足
> （403，剩余 ✦0.0226 / 需要 ✦0.0238），未执行。本文是自查结果。
>
> 关联：`docs/SQS磁态阻塞-TB2J侧问题单-20261108.md`（问题单）

## 0. 结论速览

| TB2J 侧主张 | 裁决 | 依据 |
|---|---|---|
| `spin_states()` 的 AFM 在随机胞上退化成"按列表位置交替" | ✅ **成立**，且比它说的更确定 | `main_spin_screen.py:126-129` 用 `enumerate(species)` 的全局下标；乱序胞上实测量得符号按列表位置走 |
| 应改用 Cr–Cr 距离矩阵做 max-cut | ✅ **数学上正确且必然成功** | bcc NN 图 bipartite ⟹ Cr 子图（诱导子图）必然 bipartite ⟹ max-cut 恒为满分 |
| "cut fraction < 0.6 则考虑非共线"这个诊断 | ❌ **是死代码** | cut fraction 恒 = 1.000，永不触发 |
| 静态预筛（nm vs fm，不动几何）成本低且敏感 | ✅ **成立** | B2 AlCr 的 283.7 meV/atom 本身就是 **ISYM=2 的单点静态**（a=3.0794 Vegard），不是弛豫值 |
| `m_cr` 可作初猜上限、不能当预期值 | ✅ 成立 | 有序 B2 配位 8 全同种；无序相配位不同 |
| `order` / `tc_sign` 不能外推到无序相 | ✅ 成立 | `order` 是 2 原子胞的基态磁序；`tc_sign` 由 `kind` 派生，是 TDB 的 TC 符号，不含几何 |
| `tier` 是"数据质量等级" | ❌ **理由错** | `htvasp/tb2j/recipe.py:196-199` 里 `tier` 与 `m_cr`/`order` 同属 "Magnetic classification"（纳入 TB2J 池的分类），质量等级是 `gates_passed` / `moments_verified` |
| Cr-Nb / Cr-Ta 的 `magnetic_policy` 是 `confirmed_branch` | ❌ **事实错误** | 实际是 **`nonmagnetic`**。这个错误反而**削弱**了它的论证（见 §4） |

## 1. bcc 近邻图是 bipartite 的——而且 bipartition 就是 A/B 子晶格

实测（16 站点 bcc 超胞，a = 2.8597 Å）：

```
distinct distances: 2.4766  2.8597  4.0442  4.9531
  d=2.4766 (NN, a√3/2):  same-sublattice 0,   cross 64   ← 全部跨子晶格
  d=2.8597 (2NN, a):     same 24,  cross 0              ← 全部同子晶格
  d=4.0442:              same 24,  cross 0
  d=4.9531:              same 8,   cross 0
```

`networkx.is_bipartite()` 在 16 站点全 Cr 胞上返回 **True**，且它的着色
= `{0..7}`（角型，frac 坐标全为 0 或 0.5）vs `{8..15}`（体心型，含 0.25/0.75）。

**这就是 bcc 的 A/B 子晶格。** 这是个已知事实：bcc 结构可以看作两套简单立方
子晶格相互穿插，最近邻只跨子晶格。

### 1.1 由此得到的确定结论

```
bcc NN 图 bipartite
  ⟹ 任意诱导子图 bipartite（图论定理）
  ⟹ Cr 子图（任意排布）必然 bipartite
  ⟹ max-cut 必然满分
```

我跑了 200 + 2000 个随机 Al₈Cr₈ 排布验证：**200/200 bipartite，cut fraction 恒 = 1.000**。

**所以 TB2J 侧的 max-cut 方案在数学上是正确的**，而且不需要"近似"——
greedy BFS 二分就能给出精确解。它只是把一个本来平凡的问题写成了搜索问题。

## 2. 但它的诊断判据是死代码

它提出：

> 如果 max-cut 截断率低（比如 <60%），说明不存在好的二分，那这个体系该考虑非共线或顺磁。

**在本体系里这个条件永远不会为真。** cut fraction 恒为 1.000（因为子图必 bipartite），
所以"截断率 <60%"这个分支是死代码。

**如果真要做"是否该考虑非共线"的诊断**，正确的位置不是 NN 子图，而是：

- **2NN 壳层**：2NN 键全部**同子晶格内**（24 条全是 same-sublattice）。所以
  FM 在 2NN 上是"对齐"的，而 AFM（按子晶格分）在 2NN 上是"反向"的。
  **两种排布都是自洽的候选态**，谁胜取决于 NN 反平行 vs 2NN 对齐的能量竞争。
  这正是 `BCC-Cr-Cr-2`（AFM，1.134 μB）与 `BCC-Al-Cr-2`（FM，2.535 μB）
  局域矩差异的来源。

- **Cr 子图连通性**：2000 个随机排布里只有 1 个出现"Cr–Cr 无任何 NN 键"。
  若发生，AFM 初始化在物理上无意义（无 NN 反平行对），此时应退化为 nm/fm 二选一。

## 3. 静态预筛：成立，我原先的怀疑不成立

我上一轮怀疑"283.7 meV/atom 是弛豫后的值，静态点显现不了"。**这是错的。**

记忆记录原文（`b2-alcr-strongly-magnetic.md`）：

> 2026-10-11 Stage 0A（B2 AlCr，2 原子常规胞，a = 3.0794 Å Vegard，
> ENCUT 520 / EDIFF 1e-6 / ISYM 2 / NCORE 8 / **k=16 shift 0.5** / ISMEAR=1）
>
> | ISPIN=2，Al 1.0 / Cr 3.0 | −6.65691928 | −283.682 | 2.7439 μB | Al −0.046 / Cr +2.655 |

`ISYM=2` + `k=16` 的单次 SCF，**几何固定在 Vegard 体积上**——这就是静态点。

**所以"283 meV/atom 的差距在静态层面完全显现"是对的。**

**但仍需一个限定**：这证明的是"在 Vegard 体积这一点上 nm 与 fm 差 283 meV/atom"，
**不等于**"在各自最优体积上也差这么多"。静态预筛作为**发现**手段是有力的
（能明确区分磁性/非磁实现），作为**定量**手段则会把两种磁态最优体积的差异漏掉。

## 4. TB2J 侧的事实错误，方向对它不利

它说：

> BCC-Cr-Nb-2 和 BCC-Cr-Ta-2 的 `magnetic_policy` 是 `confirmed_branch`，但收敛后全零。
> 所以"端基判定为磁性"这个前提本身在部分端基上就不成立。

实际文件：

```
BCC-Cr-Nb-2:  magnetic_policy=nonmagnetic  kind=nonmagnetic  init=2*3.0  net=0.0
BCC-Cr-Ta-2:  magnetic_policy=nonmagnetic  kind=nonmagnetic  init=2*3.0  net=0.0
```

**`magnetic_policy` 明确写的是 `nonmagnetic`。**

这意味着：端基判定**正确识别**了这两个体系的非磁性。用它来论证"端基不可靠"
是反的——它恰恰是端基判定可靠的一个例子。

**但这两份文件里确实有一条有价值的信息，只是要换个说法**：

> `magnetic_policy=nonmagnetic` 但 `initial_moments=2*3.0` ——
> **初猜用了磁性起步，结论是非磁**。这说明流程是"先给磁矩、再让 SCF 收敛判定"，
> 而不是"按初猜分类"。这一点支持静态预筛的做法（给足初猜，看收敛结果）。

## 5. 修正后的建议方案

### 第五.1 SQS 的 AFM 初猜（替代 max-cut）

不需要 max-cut。因为 bcc 子晶格 bipartition 是结构性的，直接写：

```python
def sublattice_moments(structure, magnetic_element="Cr", moment=3.0):
    """+moment on bcc A-sublattice Cr, -moment on B-sublattice Cr.

    The bcc nearest-neighbour graph is bipartite, and its bipartition is the
    A/B sublattice: every NN bond crosses it.  So an AFM start is simply
    "opposite signs on the two sublattices" -- no graph search needed.

    The sublattice a site belongs to is decided by whether its fractional
    coordinates are multiples of 1/2 (A, corner-type) or include odd quarters
    (B, body-centre-type).  That is a convention on the *template*, not on the
    site list order, which is what `main_spin_screen.spin_states` uses.
    """
```

判据：位点的分数坐标是否都落在 {0, 0.5} 的整数倍上（A 子晶格）还是含 0.25/0.75（B 子晶格）。

**验证方法**：与 `nx.bipartite.color` 的结果比对，必须 100% 一致（我已在 16 站点胞上验证过）。

### 第五.2 静态预筛保留，但加两条限定

1. **判据用相对值，不用绝对值**：只判"fm 明显优于 nm"还是"两者在 5 meV/atom 内"，
   不做磁性优势的定量报告。
2. **必须同时报磁矩**：B2 AlCr 的例子说明"能量几乎不变但磁矩归零"是可能的
   （`ISPIN=2 MAGMOM 全 0` 给出 −0.000 meV/atom、−0.0009 μB）。只看能量会漏掉
   "初猜导致的假非磁"。

### 第五.3 顺序

1. **静态预筛**（nm / fm 两支，固定 Vegard 几何）→ 找出哪些实现是磁性的（便宜）
2. 对磁性实现加 **AFM**（子晶格符号）做**弛豫**筛查 → 三支比较
3. 若某实现"nm / fm / afm 三支在 5 meV/atom 内且磁矩都 < 0.3 μB" → 判为非磁，取其一支

## 6. 还没解决的问题（留给 TB2J 侧或后续）

1. **实现间磁态不一致怎么聚合**：同一个二元的不同 SQS 实现可能落到不同磁序。
   混合焓是各实现的平均，但"平均不同磁序的能量"在物理上不成立。需要决定：
   取最低能实现？还是每个实现各自最稳磁态再平均？
2. **AFM 的相对符号简并**：若 Cr 子图不连通（2000 个随机排布里出现 1 次），
   各分量之间的相对符号是任意的，存在多个等能 AFM 解。
3. **磁态对 Hmix 的传导**：目前只知道"磁态会让能量差 283 meV/atom 量级"，
   但**不知道**这个差在 Hmix（差值）里会抵消多少。端点与 SQS 点若磁态不同，
   差值里会混入磁能差。这一点需要在预筛之后专门检查。

## 7. 复现

本文所有几何/图论结论均可用 `pymatgen` + `networkx` 复现，无需 VASP：

```python
from pymatgen.core import Structure, Lattice
import networkx as nx, numpy as np

a = 2.8597
base = Structure(Lattice.cubic(a), ["Cr", "Cr"], [[0, 0, 0], [0.5, 0.5, 0.5]])
s = base.copy(); s.make_supercell([2, 2, 2])
dm = s.distance_matrix
dnn = a * np.sqrt(3) / 2

g = nx.Graph()
g.add_nodes_from(range(16))
for i in range(16):
    for j in range(i + 1, 16):
        if dm[i, j] <= dnn * 1.05:
            g.add_edge(i, j)
assert nx.is_bipartite(g)          # bcc NN graph is bipartite
colour = nx.bipartite.color(g)
assert set(n for n in colour if colour[n] == 1) == set(range(8))   # = A sublattice
```
