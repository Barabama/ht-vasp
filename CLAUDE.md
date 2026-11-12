# ht-vasp — 高通量 VASP 工作流（atomate2/jobflow）

给 AI 的操作指南。架构叙述见 [docs/项目架构说明.md](/nfs_hdd/2025/gaominliang/ht-vasp/docs/项目架构说明.md)，
自定义 workflow 写法见 [docs/自定义atomate2工作流.md](/nfs_hdd/2025/gaominliang/ht-vasp/docs/自定义atomate2工作流.md)。
本文件只写"做任务时立刻要用的入口、约束和坑"。

## 环境与测试

```bash
cd /nfs_hdd/2025/gaominliang/ht-vasp
.conda/bin/python -m pytest tests/ -q      # 真正的跑法；2026-11-09: 503 passed, 6 skipped, 1 pre-existing fail
```

- 前缀环境 `.conda/`（Python 3.12，已 editable install）；**不要** `conda activate htvasp`（裸名已失效）。
- `tests/test_<workflow>.py --unit` 是老脚本的自研 runner，**仍能跑但已不是主入口**
  （如 `python tests/test_oj.py --unit` → 8/8）。新测试一律写成 pytest 函数。
- 已知既有失败：`tests/test_nscf.py::test_flow_makers`（`flow_makers` 解包得到 2 个而非 4 个 maker）。
  改 NSCF 之前先确认是不是要一起修。
- `tests/fixtures/` 内嵌一份真实 DFPT 作业目录，所以 collector/ordering/stability 测试不需要 scratch。
- 需要 `MP_API_KEY`（`.env`）；VASP 通过 `module load vasp-cpu` 或 `SlurmConfig` 里的 `vasp_cmd` 取得。

## 入口脚本

| 脚本 | 用途 / 主要 flag |
|---|---|
| `main_oj.py` | OstravaJ：`--oj NAME`、`--relax NAME`、`--batch`、`--slurm`、`--dry-run`、`--rerun` |
| `main_qha.py` | 有限位移 QHA / static：`-n NAME`、`-j static\|qha`、`-c`、`-s`、`--rerun` |
| `main_dfpt_qha.py` | DFPT-QHA 门户：`-n`、`--batch FILE`、`-s`、`--dry-run`、`--rerun`、`-c`、`--run-id` |
| `main_spin_screen.py` | Cr 自旋筛选（nm/fm/afm）：`--batch`、`--slurm`、`--constrained-afm`、`--reanalyse` |
| `main_sqs.py` | SQS-mixing：`--generate/--endpoints/--points/--collect/--status/--validate` + `-n/-b/-s/-r/--run-id/--dry-run` |
| `main_w90.py` | **新 84 端基池**的 W90→TB2J 门户（见下节） |
| `main_w90_old.py` | Co-Fe-Mn-Ni 旧池管线（`main_w90-v2` recipe 指纹与 44 个归档 run 的 resume，**不要动**） |
| `conioh_nscf.py` | (Co,Ni)(OH)2 及 S 掺杂的 NSCF（`--tick`、`--slurm`、`--batch`、`--force`） |
| `nscf_plot.py` / `check_store.py` / `tmp_gen_psk.py` | DOS+能带绘图 / store 调试 / mcsqs 结构生成 |
| `ostravaj/ostravaj.sh` | OstravaJ 外部二进制包装（`htvasp/oj/` 调用它） |

> 已删除的旧脚本：`temp_v_e_fit.py`、`temp_gibbs_fit.py`（EOS/G(T) 拟合现由
> `htvasp/dfpt_qha/qha.py` 的 `birch_murnaghan_3rd()` 与 `main_dfpt_qha.py` 承担；
> 老文档里若引用这两个脚本，属于过时信息）。

**工作线总览见根目录 [`WORK_LINES.md`](/nfs_hdd/2025/gaominliang/WORK_LINES.md)；汇报时写明本次属于哪条线的哪个分支。**

专题文档按需查：`docs/DFPT-QHA模块使用指南.md`、`docs/TB2J新池执行状态-20261102.md`、
`docs/OJ模块使用指南.md`、`docs/magmom-guide.md`、`docs/SQS-工作线总览-20261107.md`、
`docs/上游数据对接说明-em-tdb-v2-20261023.md`。目录清单以 `ls docs/` 为准。

所有 `run_flow()` 默认 `resume=True`；`--rerun`/`--force` 才丢弃 resume。先 `--dry-run` 看计划再提交。

## 目录与数据约定

```text
htvasp/
  workflows/    Worker 实现（base/relax/static/nscf/qha/dfpt_qha/oj/tb2j/sqs_mixing）
  dfpt_qha/     DFPT-QHA 子包（input_set/jobs/flow_jobs/maker/phonons/stability/input_audit/qha/task_doc）
  oj/           OstravaJ 子包（input_set/jobs/maker/task_doc/scan_supercell/supercell_suggest）
  tb2j/         TB2J 子包（recipe/gates/magmom_source/context/magnetic_contract/input_set/jobs/maker）
  slurm/        SlurmConfig + SlurmJobManager（sbatch --wrap）
  utils/        local.py（自定义 resume runner）、outcar_structure.py、vasp_handlers.py
  model/        endmember.py、magmom.py（MAGMOM 单一来源）、dfpt_qha_pool/recipe.py、sqs*.py

data/endmembers/<name>/<flow>/store.json      旧 8 元素池（Co-Fe-Mn-Ni …）的产物
data/endpoints/<name>/{dfpt-qhaflow,tb2jflow,magnetic-state.json,tb2j-recipe.json}   新 84 端基池
data/remote/B5070/...                          B5070 产物的镜像（部分端基本地只有镜像）
config/dfpt_qha_batches/MANIFEST.md            端基状态表（由 scripts/gather_status.py 生成）
scripts/w90/  scripts/legacy_qha_pool/  scripts/gate2/   离线分析与重放工具
docs/         专题文档（TB2J新池执行状态、DFPT-QHA模块使用指南、SQS-*、端点一致性审计 …）
```

- store 是 `JobStore(JSONStore)`；计算在 `/nfs_ssd/tmp/<name>-<uuid[:8]>`，完成后搬到 `store_dir`。
- 结构命名 `{BCC|FCC|HCP|SER}-{Elem1}[-{Elem2}]`；结果 JSON `<name>-<workflow>.json`。
- **`data/` 在 `.gitignore` 里**（第 230 行 `data/`）。`data/endpoints/*/tb2j-recipe.json`、
  `magnetic-state.json` 等是**不受版本控制的数据**，改动不会出现在 git diff 里，删了也没法从 git 恢复。

## TB2J / W90 门户（`main_w90.py` + `htvasp/tb2j/`）

分层是最近的刻意重构，改之前先认清边界：

| 层 | 文件 | 规则 |
|---|---|---|
| 配方机制 | `htvasp/tb2j/recipe.py` | `WindowRecipe` + 三个 policy（`archived` / `outer` / `d_manifold`）。**不含任何端基名**；新证据应扩展参数，不要加 if 分支 |
| 质量门 | `htvasp/tb2j/gates.py` | Gate1 disentangle 收敛、Gate2 每原子 `ORBITALS_PER_ATOM=9` 个 Wannier、Gate3 矩与 VASP 比对、Gate4 `symmetry_gate`（对称等价位点矩必须相等） |
| MAGMOM 来源 | `htvasp/tb2j/magmom_source.py` | `resolve_initial_moments()`；helper 的双源断言当前不可达，真实防护在调用点 |
| 端基声明 | `data/endpoints/<name>/tb2j-recipe.json` | 数据，不写进代码；`main_w90.py` 只读 |
| 离线审计 | `scripts/w90/tb2j_basis_audit.py` | 不跑 VASP 即可回答：基组是否过门、对称性是否被破坏、Wannier 归属权重 |

必须遵守：

1. **不要在 `main_w90.py` 里硬编码端基名**。`TB2J_ENDPOINTS` 由 `load_recipes()` 从 json 汇总得到；
   加端基 = 加一个 json，不是改代码。`RECIPE_SCHEMA="htvasp-tb2j-recipe/v1"` 不匹配会直接抛错。
2. **MAGMOM 两条路径互斥**：`GLOBAL_INCAR["MAGMOM"]` 用元素字典，`moments=` 用按位列表；
   同时出现时 pymatgen 会优先字典、**静默**丢掉按位列表（AFM 会变成 FM 起点）。注意
   `assert_single_magmom_source(incar)` 只检查一个 `MAGMOM` 值，内部要求同一值既为 dict 又为 list，
   该分支结构上不可达；当前有效保护是 DFPT-QHA 的早退及 TB2J 的 `pop("MAGMOM")`。
3. **归档 W90 的 `initial_moments` 按源 OUTCAR 的 POTCAR 物种顺序写**，而 `relaxed_structure()` 的顺序可能来自另一次运行。
   `per_site_moments()` 会读源顺序并比对，不匹配就抛错——**不要改成"猜一个置换"**，那正是它要防的错（会把 3.0 μB 放到非磁性元素上）。
4. **W90 SCF 必须 NCORE=1 / KPAR=1**，`NPAR = NTASKS`，且 `--ntasks` 必须与 `SlurmConfig.ntasks` 一致；
   不一致会让 VASP 静默改 NBANDS 并与 `wannier90.win` 的 `num_bands` 脱节。
5. 判定"能不能用"用 gate，不要用"跑完了"。历史上 `FCC-Cr-Zr-4` 收敛但 Zr 矩**符号错**，
   `FCC-Cr-Hf-4` 收敛却把 28 个 Wannier 给了 Hf、8 个给 Cr。
6. 新池门户默认 `--nodelist=429e`、`--ntasks 32`；旧池 `main_w90_old.py` 的 resume 行为不要动。

## Worker 框架约束

- 新 workflow：继承 `htvasp/workflows/base.py` 的 `Worker`，实现 `_make_flow()`，覆写 `get_result()`
  （正确的输出 job name 正则），并在 `workflows/__init__.py` 导出。
- INCAR 分层：`Worker.__init__` 默认 → 调用方 `global_incar` → 每步覆盖（`relax_incar`/`static_incar`/…）
  → `user_incar_settings`。改默认值请想清楚落在哪一层。
- `MAGMOM` 写成元素字典（`{"Cr": 3.0}`），由 atomate2 展开到每个位点；按位列表只在需要 inequivalent 起点时用。
- 结构/输入/输出一律用 pymatgen + atomate2 set generator（`RelaxSetGenerator` 等）与 task doc，
  不要手写 POSCAR/INCAR 解析；custodian `VaspErrorHandler` 已在 `Worker` 内接好。
- `htvasp/utils/local.py` 的 `run_locally_custom()` 靠恢复旧 UUID 让 OutputReference 跨运行生效；改它要同时看 `tests/test_local_resume.py`。

### `scripts/` 下的一次性诊断脚本也受同一条约束

生产代码早就走 pymatgen/atomate2，但 `scripts/` 下的探针脚本大量手写 VASP 输入。
**`scripts/p05_hf_ti_magnetic_branch.py` 是一个反面教材**：它手写 POSCAR 字符串、
手写 INCAR 文本、手写 KPOINTS、用 `cat` 拼 POTCAR，结果连错三次
（`Gamma` vs `Monkhorst` → 145 meV/cell；`POT_GGA_PAW_PBE_54` 的 `Ti_sv 26Sep2005`
而非 pre-54 的 `07Sep2000`；`NBANDS` 32 而非归档的 20），
而**三次的错误结果看起来都完全合理**（收敛、磁矩对得上到 3 位小数）。

用 pymatgen 重写时，正确的映射是：

| 手写 | 改为 |
|---|---|
| 拼 POSCAR 三行晶格 | `Structure(Lattice.cubic(a), ["Hf","Ti"], [[0,0,0],[.5,.5,.5]])` 然后 `Poscar(...).write_file` |
| 逐行写 INCAR | **`Incar.from_file(归档 INCAR)` 起底**，再用 `user_incar_settings` 覆盖 |
| 手写 KPOINTS scheme 行 | `Kpoints.monkhorst_automatic([16,16,16], [0.5,0.5,0.5])` |
| `cat Hf_pv/POTCAR Ti_sv/POTCAR > POTCAR` | `VaspInputSet` 由 `PMG_VASP_PSP_DIR` 解析（但要确认它选到哪个版本）|
| 正则读 `energy(sigma->0)` | **只用 `Outcar(path).final_energy`**（IBRION=8 时 `Vasprun.final_energy` 差最多 36.8 meV/cell）|

**与归档可比时的正确做法**：仍然用 pymatgen 构造，但把与默认值不同的项
（KPOINTS scheme、POTCAR 版本、NBANDS）**显式传参覆盖**，并在注释里写"为什么偏离默认"。
不要退回手写。

**自检**：脚本里有没有对 `"POSCAR"` / `"INCAR"` / `"KPOINTS"` / `"POTCAR"` 的字符串写操作？
有就改，或者在那一行上方注明属于 `AGENTS.md` §「允许例外的三种情况」里的哪一种。

### ⚠ 四个实测陷阱（2026-11-11，详见 `AGENTS.md` §四条实测反例）

**1. Set 类的默认值会改物理。** 实测 `StaticSetGenerator` 对 Hf-Ti 2 原子胞给出
`GGA = Ps`（PBEsol）、`ISMEAR = -5`、`MAGMOM = [0.6, 0.6]`、`LAECHG = True`、
`Gamma 7×7×7`。所以**标签必须从归档 `Incar.from_file()` 起底**，Set 类只当载体。
详见 `AGENTS.md` §「Set 类只是载体」。

**2. `NBANDS` 会被 MPI 并行度静默改写。** 写了 `NBANDS = 20`、没有写 `NCORE`、
且 `--ntasks=32` 时，VASP 打印 `I found NBANDS = 20. Now, NBANDS = 32.` 并真的用 32。
归档那次能保持 20 是因为它带 `NCORE = 8`（NPAR=4，20 是 4 的倍数）。
**且这个差异在能量上不可见**（多出来的 12 条带是空的），所以对账看不出来。
判据只能读 `Vasprun.eigenvalues` 的第二个维度，或 OUTCAR 的 `Now, NBANDS` 行。

**3. `Vasprun.final_energy` 对 IBRION=8 不等于 `energy(sigma->0)`。**
实测 305/305 个 DFPT 胞全都不同，最大 **36.8 meV/cell**，且偏差随体积变化会扭曲 EOS。
`Outcar.final_energy` 才对；只有 vasprun 时取 `ionic_steps[-1]["e_0_energy"]`。

**4. `MAGMOM` 的 `0.0` 会被 pymatgen 当 falsy 丢弃。**
`{"Hf":0.0,"Ti":3.0}` + site `[1,1]` → `[1.0,3.0]`，**请求的非磁起点静默丢失**。
这正是要测"磁态是否存在"时最需要的那条分支。按位点和元素字典来源必须在调用点显式互斥；
当前 `assert_single_magmom_source()` 不能作为该约束已被验证的证据。

## 纪律

1. 提交前确认集群/节点/分区/CPU/内存、输入输出与日志绝对路径、是否覆盖已有结果（见根目录 `clusters.md`）。
2. `data/endmembers/`、`data/endpoints/`、`data/remote/` 里的归档产物是**证据**：不覆盖、不移动、不整目录清理；
   需要修就新开 `--run-id`。
3. 物理量必须带单位与来源：能量用 `energy(sigma->0)`；QHA 消费的是展宽外推值，不是 `energy without entropy`。
4. 磁性与非磁性结论要有门控证据（`spin-screen.json`、`magnetic-state.json`、gate 结果），不要用单次能量差下结论。
5. `main_qha.py --targets` / `--batch` 这类批量入口会一次提交很多作业，先 `--dry-run`。
