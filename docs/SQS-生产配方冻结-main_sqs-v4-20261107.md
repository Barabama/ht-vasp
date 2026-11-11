# SQS-mix 生产配方冻结（`main_sqs-v4`，2026-11-07）

> ## ⚠ 状态更正（2026-11-07 晚）：这是**协议候选**，不是可在全池上执行的生产 recipe
>
> 审查（`docs/SQS-审查记录-20261107.md`）确认本文件有三处不能直接照做：
>
> 1. **§2 k 网格不成立**。`reciprocal_density=200` 在 32 站点上只给 50–108 个 k 点，
>    而收敛证据要求 **6×12×12 = 864 点**。且 ISIF=8 下体积变化 +46%，同一 density
>    在 relax 起步与 static 时给出不同网格 —— 两阶段不在同一能量面。
> 2. **§3 适用范围不成立**。文中未限定体系范围；`main_sqs.py` 的 `STRUCTURE_NAMES`
>    实际是含 V 的旧 Al-Nb-Ti-V 六元组，与 7 元素池的 21 个 BCC 二元只重叠 3 个。
> 3. **§7 检查表未完成**。k 精度、含 Cr 磁态、18 个模板均未解决。
>
> 下文除这三处外，ISIF/ENCUT/EDIFFG/MAGMOM 的取值与依据仍然有效。
> 当前状态与下一步见 `docs/SQS-工作线总览-20261107.md`。

> ~~**状态：已冻结。**~~ 这是 SQS 混合焓生产数据的唯一协议。
> 任何偏离都必须作为独立实验记录，不得混入生产数据链。
>
> 前端：`main_sqs.py`；工作流：`htvasp/sqs/maker.py` + `htvasp/workflows/sqs_mixing.py`
> 消费者：`em-tdb`（Hmix → Redlich-Kister L0/L1 → TDB）

## 1. 一句话

**ISIF=8（锁形状、离子+各向同性体积弛豫）、ENCUT=520、k 密度 200（atomate2 金属默认）、
MAGMOM 取自 `htvasp.model.magmom` 公共表。**

## 2. 生效 INCAR

### relax（`IBRION=2`，几何弛豫）

| 标签 | 值 | 依据 |
|---|---|---|
| `ENCUT` | 520 | 收敛测试：520→560 的 ΔV_eq = −0.0042%，ΔHmix = −0.024 meV/atom |
| `PREC` | Accurate | — |
| `ALGO` | Normal | 记忆：16-site 胞上 Fast(RMM-DIIS) 不收敛 |
| `ISIF` | **8** | 已冻结：离子+体积、形状锁定（见 §4） |
| `EDIFF` | 1e-6 | — |
| `EDIFFG` | **−0.01** | v6 加严：−0.05 遗留最多 3.02 kB 残压 |
| `NSW` | 200 | — |
| `POTIM` | 0.2 | — |
| `ISYM` | 2 | — |
| `LREAL` | False | — |
| `LASPH` | True | — |
| `LMAXMIX` | 4 | — |
| `ISMEAR` / `SIGMA` | 1 / 0.2 | 项目 σ 扫描结论 |
| `ISPIN` | 2 | — |
| `MAGMOM` | 公共表 | `htvasp.model.magmom.MAGMOM_BY_ELEMENT` |
| `NELM` / `NELMIN` / `NELMDL` | 200 / 6 / −6 | — |
| `LWAVE` | True | 传给 static |
| `LCHARG` | False | — |

### static（`IBRION=-1`, `NSW=0`，干净 SCF）

与 relax 相同，除：

| 标签 | 值 |
|---|---|
| `IBRION` / `NSW` | −1 / 0 |
| `ISTART` / `ICHARG` | 0 / 2 |
| `ISIF` | 2（静态无意义，取保守值） |
| `LWAVE` | False |

### KPOINTS

```python
SQS_RELAX_RECIPROCAL_DENSITY = 200
SQS_STATIC_RECIPROCAL_DENSITY = 200
```

`reciprocal_density = 200` 是 **atomate2 的 `reciprocal_density_metal`**
（`atomate2/vasp/sets/base.py`）。实际网格：

| 胞 | 网格 |
|---|---|
| 32 站点 4×2×2 | **15×31×31**（14 415 k 点） |
| 16 站点 2×2×2 | **31×31×31** |
| 2 原子常规胞 | 62×62×62 |

溯源与成本警告见 `docs/SQS-收敛性测试-20261107.md` §8。

## 3. 与 `main_sqs-v3` 的差异

| 项 | v3（旧） | v4（冻结） | 原因 |
|---|---|---|---|
| ENCUT (relax) | 400 | **520** | 旧值与 static 不一致；收敛测试确认 520 足够 |
| PREC | Normal | Accurate | — |
| ALGO | Fast | **Normal** | Fast 在该体系不收敛 |
| EDIFF | 1e-5 | 1e-6 | — |
| EDIFFG | −0.05 | **−0.01** | 残压未收敛 |
| ISYM | 0 | **2** | — |
| LREAL | Auto | **False** | — |
| LASPH / LMAXMIX | 未设 | **True / 4** | 过渡金属需要 |
| MAGMOM | **未设**（VASP 缺省 1.0） | **公共表** | 缺省会给出没人选的铁磁初值 |
| ISIF | **3** | **8** | 见 §4 |
| k 密度 | 64 | **200** | 64 是 atomate 非金属默认，未收敛 |

**v3 的 manifest 会被 recipe 门禁拒绝**（`main_sqs.py` 的 `_assert_current_batch`），
这是有意设计。旧批次需 `--rerun` 重新生成。

## 4. ISIF=8 的依据

四条独立支撑：

1. **文献**：Ghosh 2008（Acta Mater 56, 3202, DOI 10.1016/j.actamat.2008.03.006）
   Step II"体积+离子弛豫、形状固定"≡ ISIF=8，称其"最代表真实无序态"，且 CE 与
   不弛豫形状的 SQS 更吻合。全文 0 处 "ISIF"。
2. **判据**：Shin 2006（CALPHAD 30, 375）：全弛豫若离开母相晶体结构 → 不是该相。
3. **端基对照**：DFPT-QHA 全池 42 个 ISIF=3 平衡弛豫的端基**全部保持立方**；
   SQS 在 ISIF=3 下拉成 a/b = 1.12–1.34。破缺是无序构型特有。
4. **有限尺寸**：形状项 16→32 站点从 −43.2/−54.7 降到 −20.6/−27.9 meV/atom，
   保留率 0.477/0.510 ≈ 1/N。

ISIF=3 保留为**敏感性对照**，作为独立任务与独立数据标识，不混入生产拟合。

## 5. 已知系统误差（必须随数据披露）

| 来源 | 量级 |
|---|---|
| k 网格（2×4×4 vs 3×6×6 vs 4×8×8） | +1.39 / +1.32 meV/atom，**未进平台** |
| 端点网格自身跨度（4×4×4 → 8×8×8） | Al 7.68、Nb 10.37 meV/atom |
| EDIFFG 残压（−0.05 → −0.01） | 0.45 meV/atom（≈43 J/mol-atom） |
| 32 站点实现散差（ISIF=8） | **25.48 meV/atom** |
| ISIF 协议差（3 vs 8） | 43–55 meV/atom（**不混用**，非误差） |

注意：25.48 meV/atom 是**单成分、两实现的差值**，不是标准差，不可外推为全池
TDB 参数的通用不确定度（见 Fable 审查 §3）。

## 6. 数据可用性判定

| 数据 | 状态 |
|---|---|
| v3–v6（2×4×4 / 4×4×4，全零 MAGMOM） | **方法学证据，不是生产数据**。k 密度未收敛，MAGMOM 已换 |
| v7（收敛测试） | 方法学证据 |
| v8（MAGMOM 对照） | 方法学证据（证明 Al-Nb 初值无关） |
| **生产数据** | **尚未产生**。下次 `main_sqs.py generate --rerun` 起 |

## 7. 放量前最后检查

- [x] ENCUT 收敛（520 通过）
- [x] EDIFFG 加严（−0.01）
- [x] MAGMOM 单一来源（公共表 + Al-Nb 初值无关已验证）
- [x] ISIF 冻结（8）
- [x] k 密度改为 200
- [ ] **k 密度 200 的单点实测成本**（尚未跑过；15×31×31 vs 2×4×4 是 450 倍 k 点，
      不能按旧数据外推）
- [ ] 含 Cr 二元必须验证磁态（B2 AlCr 零初值差 283.7 meV/atom 的先例）
- [ ] 其余 15 个二元需先补 Cr/Hf/Ta/Zr 模板

## 8. 相关文档

- `docs/SQS-收敛性测试-20261107.md` — ENCUT/KPOINTS 扫描 + §8 k 密度溯源
- `docs/SQS-ISIF8-验证矩阵-20261102.md` — 三层验证矩阵（ISIF 自由度分解、端元、32 站点）
- `docs/SQS-受控重算BCC-Al-Nb-20261101.md` — 受控重算结果 + §11 文献依据
- `docs/archive-sqs-mix/ISIF8方案-科学审查-20261027.md` — 改生产前的源码级审查
- `docs/MAGMOM-W90移交提示词-20261106.md` — w90 侧的 MAGMOM 决策移交
