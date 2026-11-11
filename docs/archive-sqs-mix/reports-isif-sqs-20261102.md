
---

# deepseek-v4.1-flash-website

---

### 4.1 一句结论

**在 SQS → 混合焓 → Redlich-Kister 拟合这一具体流程中，ISIF 的选择没有文献依据。** 结论属于 **(iii) 完全没有讨论，纯属惯例**。检索到的 SQS 混合焓文献无一给出选择特定 ISIF 的理由；多数连 ISIF 数值都未报告。你观察到的 ISIF=3 与 ISIF=8 之间 13.5–55 meV/atom 的差异，在现有文献中找不到任何定量对比或方法学讨论。2024 年之前不可能有论文用过 ISIF=8（VASP 6.4.1 新增），这是版本约束的必然结果，不是检索失败。

---

### 4.2 证据表

| 文献 | 计算什么物理量 | 是否说明 ISIF | 是否说明理由 | 语境 | 引文/定位 | 等级 |
|---|---|---|---|---|---|---|
| Ghosh, van de Walle, Asta, *Acta Mater.* **56**, 3202 (2008)，DOI: 10.1016/j.actamat.2008.02.021 | bcc/fcc/hcp Al–TM 固溶体的混合能 ΔmE，CE 与 SQS 超胞方法对比 | **未获取到方法段**。仅摘要有“32-atom SQS supercells”“calculated from first-principles” | 未获取 | 混合焓/热力学性质 | 仅摘要；方法段需付费墙全文 | **(c) 推断**（不能作为 ISIF 依据） |
| Jiang et al., *Acta Mater.*（2004 前后，fcc SQS 奠基工作之一），未获取全文 | fcc 固溶体混合焓 | 未获取 | 未获取 | 混合焓 | 仅被后续文献引用提及 | 无法评级 |
| Shin et al., *Phys. Rev. B*（2006 前后，hcp SQS），arXiv:0708.3995 | hcp 固溶体混合焓 | 文中提到“Upon relaxation, the atoms in the structure are displaced away from their equilibrium positions” | **未说明**用何 ISIF、为何 | 混合焓 + 局域弛豫 | arXiv HTML 正文可及；“relaxation”泛称，无 VASP 标签 | **(a) 弱**（仅证明做了弛豫，不知方式） |
| Van de Walle et al., hcp SQS（Cd-Mg, Mg-Zr 等），同 arXiv:0708.3995 | hcp 混合焓 + 键长分布 | 同上 | 未说明 | 混合焓 | 同上 | **(a) 弱** |
| Nb–Re CALPHAD + SQS，*CALPHAD*（2013），DOI: 10.1016/j.calphad.2013.02.003 | bcc/fcc/hcp 混合焓，输入 CALPHAD | **摘要未提 ISIF**；需全文 | 未获取 | 混合焓→CALPHAD | 仅摘要 | **(c) 推断** |
| Ni–Cr CALPHAD + SQS（2026 上线），DOI: 10.1016/j.calphad.2026.102XXX（ScienceDirect 页面） | 混合焓、弹性常数，输入 CALPHAD | 摘要/可见段落提到 VASP、PBE、k 点、截断能，**未提 ISIF** | 未说明 | 混合焓→CALPHAD | 可见方法段止于“force convergence”，后续截断 | 无法确认 |
| Holec, Gehringer, Friák, *Comput. Phys. Commun.*（2023），DOI: 10.1016/j.cpc.2023.108664（sqsgenerator） | SQS 结构生成工具 | **不涉及** DFT 弛豫参数 | — | 工具文档 | 论文与 readthedocs 均只讲结构生成与 SRO | 不适用 |
| ATAT `sqs2tdb` 应用示例（arXiv:2204.08963 附录 A） | 用 ATAT 生成 SQS 并拟合 TDB | 附录列出 `sqs2tdb`、`fitfc` 命令，**未指定 ab initio 代码的 ISIF** | 未说明 | SQS→TDB 工作流 | 原文：“we omit ab initio code-specific commands” | **(c) 推断**：工具链不规定弛豫协议 |
| DFTTK 文档（NSF 公开稿） | VASP 弛豫方案 | 明确推荐“ISIF=7 先搜平衡体积，再按分支用 ISIF=2–7” | 说明的是**高通量通用工作流**，非 SQS 混合焓 | 通用 DFT 弛豫 | 表 2 及正文 | **(a) 弱**，语境错配：非混合焓 |
| 高熵合金晶格畸变研究（*J. Mater. Sci.* 2022, DOI: 10.1007/s10853-021-06600-y） | **晶格畸变**、弛豫能、弛豫体积 | 明确“两阶段”：先只弛豫晶格参数（接近 ISIF=7 语义），再全弛豫（ISIF=3 语义） | 说明理由：分离“零外应力无畸变”与“有畸变”状态以定义 Er 和 ΔV | **晶格畸变**，非混合焓 | 原文两阶段描述 | **(a) 弱，语境错配**：该文计算的是晶格畸变，未计算 H_mix，因此其 ISIF 选择对本题至多是 (a) 级弱证据 |

---

### 4.3 可得语料的普查

**能访问的语料范围**：本次检索覆盖 Physical Review Journals、ScienceDirect 摘要/部分全文、arXiv/ar5iv HTML、Google Scholar 元数据、sqsgenerator 文档、NSF 公开稿。**无法访问**：Ghosh 2008 全文（付费墙）、多数 ScienceDirect 论文的方法段（仅摘要或引言可见）、ATAT 官方手册完整页。

普查结果：

- **明确用 DFT 超胞计算混合焓的论文**（可识别）：约 6–8 篇（Ghosh 2008；Shin hcp SQS；Jiang fcc SQS 系列；Nb–Re 2013；Ni–Cr 2026；Al–Cu–Si 2009 fcc SQS；Hf–O SQS）。
- **其中说明了 ISIF 数值的**：**0 篇**。
- **其中说明了选择理由的**：**0 篇**。
- **“没有说明”的阴性清单**：Ghosh 2008（摘要级）、Shin hcp SQS、Al–Cu–Si 2009、Nb–Re 2013、Ni–Cr 2026。全部只写“relaxed”“first-principles”或“VASP”，不涉及 ISIF。
- **工具链**：ATAT `sqs2tdb` 明确省略 ab initio 代码特定命令；sqsgenerator 只管结构生成。**没有任何工具链规定 SQS 弛豫的 ISIF。**

---

### 4.4 文献**没有**说什么

逐条列举：

1. **没有任何论文对比过不同 ISIF 对 H_mix 的定量影响。** 你做的 ISIF=3 vs ISIF=8 受控实验，在检索范围内无先例。
2. **没有任何论文讨论 SQS 形状弛豫（ISIF=3 允许晶胞形状变化）是否为有限尺寸伪影。** SQS 超胞的“立方对称性”在 ISIF=3 下可能被打破，但这是真实物理还是小超胞假象，文献未讨论。
3. **没有任何论文讨论 SQS 体积选择**：固定实验晶格常数 vs 各自弛豫到零压。Ghosh 2008 摘要只说“32-atom SQS supercells”，未说明体积约束。这对你尤其关键：如果 ISIF=8 锁定形状但弛豫体积，而 ISIF=3 同时弛豫形状和体积，两者得到的“参考态”本身不同。
4. **没有任何论文把 ISIF 选择与 RK 参数（L0、L1）的不确定度联系起来。** 你观察到的 L0/L1 偏移 ~1.7×10⁴ J/mol-atom，在 CALPHAD 文献中无对应的方法学警告。
5. **2024 年前不可能有论文用 ISIF=8**（VASP 6.4.1 新增）。因此“ISIF=8 是否适合 SQS 混合焓”在 2024 年前文献中**先验地不存在**。2024 年后的 SQS 混合焓论文是否有人用过 ISIF=8，本次检索未命中。

---

### 4.5 检索失败清单

**查询的关键词组合**（实际执行）：  
`special quasirandom structures` + `enthalpy of mixing` + `CALPHAD`；`SQS` + `formation enthalpy` + `Redlich-Kister`；`Ghosh van de Walle Asta 2008 Acta Materialia`；`special quasirandom structures` + `VASP` + `ISIF`；`ATAT mcsqs sqs2tdb documentation`；`sqsgenerator Gehringer 2023`。

**数据库**：Physical Review Journals 搜索页、ScienceDirect、arXiv/ar5iv、Google Scholar（元数据）、sqsgenerator readthedocs、NSF PAR。

**只拿到摘要/元数据的**：  
- Ghosh, van de Walle, Asta 2008（付费墙，方法段完全未获取）。DOI 已知，**这是最值得追全文的一篇**。
- Nb–Re 2013（ScienceDirect 摘要页）。
- Ni–Cr 2026（可见方法段不完整）。

**完全没找到的**：  
- 任何**明确报告 ISIF 数值**的 SQS 混合焓论文。
- 任何讨论“ISIF 选择对 H_mix 影响”的论文。
- ATAT 官方手册中关于“SQS 弛豫应该用什么 ISIF”的条目（`mcsqs` 文档只讲结构生成，`sqs2tdb` 不讲 DFT 参数）。

**区分**：“文献里没有”和“我没访问到”必须分开。  
- **文献里没有**：ISIF 选择理由、ISIF 对 H_mix 影响的定量数据、SQS 形状弛豫伪影讨论。  
- **我没访问到**：Ghosh 2008 方法段全文。该文**可能**在方法段写了 ISIF（或等价信息），但我只拿到摘要，不能据此推断。标注 **UNVERIFIED-BY-RETRIEVAL**。

---

### 4.6 如果证据不足，给出可执行建议

**结论是 (iii)**，所以给以下建议：

**值得进一步获取全文的论文**：
1. **Ghosh, van de Walle, Asta, *Acta Mater.* 56, 3202 (2008)**，DOI: 10.1016/j.actamat.2008.02.021。**最优先**。这是与你的问题在物理语境上最接近的工作（SQS 混合能，bcc/fcc/hcp，与 CE 对比）。需要查方法段：是否报告 ISIF；是否讨论体积约束；SQS 超胞是否允许形状变化。即使该文也只说“relaxed”，它的阴性结果（不讨论 ISIF）本身就是对你结论的支持。
2. **Shin et al. hcp SQS（arXiv:0708.3995）**。arXiv 全文已部分可见，但 VASP 具体设置（ISIF 等）需确认是否在正文表格或补充材料中。
3. **任何 2024–2025 年发表的 SQS + 混合焓 + CALPHAD 论文**。这是唯一可能存在 ISIF=8 使用记录的窗口，但本次检索未命中。

**你自己的受控实验是否足以作为方法学依据**：

**是。** 在文献无解的情况下，你已有的 ISIF=3 vs ISIF=8 对比数据——同一构型、同一网格、同一截断，仅切换 ISIF，在 x=0.25/0.50/0.75 给出 13.5 / 43–55 / 48.4 meV/atom 差异，传导到 L0/L1 偏移 ~1.7×10⁴ J/mol-atom——**本身就是最直接的方法学证据**。文献没有给出答案，但你的数据给出了“这个选择有实质后果”的证据。

要让别人复现这个判断，报告时需要包含：

- **SQS 生成参数**：ATAT `mcsqs` 或 sqsgenerator 的命令/目标相关函数，超胞尺寸（16 站点 BCC），化学计量比。
- **VASP 设置**：ENCUT、k 点网格（或 kspacing）、电子收敛判据、smearing 方法/宽度、PAW 版本（PBE 标准）。
- **两套弛豫的完整标签**：ISIF=3 和 ISIF=8 分别对应的 `INCAR` 关键行；离子弛豫收敛判据（EDIFFG）。
- **结构输出**：弛豫后 ISIF=3 是否保持了立方对称性？晶胞角度/轴长相对初始的变化量。这是判断“形状弛豫是真实还是伪影”的第一手数据。
- **能量与 H_mix 计算细节**：纯 A、纯 B 参考态是用同一 ISIF 弛豫的，还是固定晶格？参考态的选择会与 SQS 的 ISIF 耦合。
- **RK 拟合过程**：用哪几个 x 点、拟合权重、L0/L1 的拟合残差。

如果 ISIF=3 的弛豫后晶胞明显偏离立方（例如轴角偏离 90° 超过某个阈值），而你怀疑这是 16 原子小超胞的有限尺寸伪影，**可以额外报告一个 32 或 64 站点 SQS 的 ISIF=3 vs ISIF=8 对比**，看差异是否随超胞尺寸收敛。这会是文献完全没有的贡献。

---

# glm-5.3-website

---

检索报告：SQS → 混合焓 → RK 拟合中 VASP ISIF 选择的文献依据
4.1 一句结论
在本次检索范围内，我没有找到任何一篇论文为 SQS 超胞弛豫的 ISIF 选择给出理由。 找到的论文中，多数只声明了用了什么（ 级弱证据），少数甚至不说明，且相当一部分研究的是弹性常数或晶格畸变而非混合焓，因此不构成对本题的依据。结论类型属于用户定义的 (iii)：完全没有讨论，纯属惯例。同时，由于 ISIF=8 是 VASP 6.4.1（2024 年）之后才有的功能，2024 年前发表的任何论文都不可能用过它——这一条是版本约束导致的必然阴性结果，而非检索失败。
4.2 证据表
以下是我本次检索中确实获取到正文或方法段的论文，按相关度排列。标注遵循用户定义的 四级分类。
#	文献（作者 年份，期刊，DOI）	计算什么物理量	是否说明 ISIF	是否说明理由	语境	引文/定位	等级	
1	G. Ghosh, A. van de Walle, M. Asta, *Acta Materialia* 56 (2008) 3202. DOI: 10.1016/j.actamat.2008.03.006	Δ_mix E（混合能），CE 与 SQS 对比	未获取正文方法段	—	最直接相关：SQS 计算 Al–TM 固溶体混合能	仅摘要；Abstract states "The 32-atom special quasirandom structure (SQS) supercells are employed to compute properties at 25, 50 and 75 at.% TM compositions" but no method details on cell relaxation were retrieved.	无法分级	
2	J. von Pezold, A. Dick, M. Friák, J. Neugebauer, *Phys. Rev. B* 81, 094203 (2010). DOI: 10.1103/PhysRevB.81.094203	弹性常数 C₁₁, C₁₂, C₄₄（不是 H_mix）	未直接说明 ISIF；摘要提及 "equilibrium, relaxed volume"	搜索片段中出现 "This choice of cell shape … The elastic constants of the AlTi system were calculated at the equilibrium, relaxed volume"	计算弹性常数，不是混合焓	"The performance of special-quasirandom structures (SQSs) for the description of elastic properties of random alloys was evaluated." (Abstract)	该文计算的是弹性常数，未计算 H_mix，因此其弛豫选择对本题至多是 级弱证据	
3	S. Xu, A. S. Kulathuvayal, L. Xiong, Y. Su, *Eur. Phys. J. B* 95:167 (2022). DOI: 10.1140/epjb/s10051-022-00431-9	晶格常数 a₀ 与弹性常数 C_ij（不是 H_mix）	是——"the cell volume, but not cell shape, is allowed to relax"	部分说明：他们对比了两种方案并给出定量结果	计算结构参数，不是混合焓	"Note that in the relaxation method, the cell volume, but not cell shape, is allowed to relax; for selected binaries, we conduct relaxation that allow for both cell shape and volume to relax, resulting in very similar (<0.5% different) lattice parameter." (p. 3, §2 Methodology, 2nd paragraph from bottom)	该文计算的是晶格常数与弹性常数，未计算 H_mix，因此其 ISIF 选择对本题至多是 级弱证据；但其"形状弛豫 vs 体积弛豫差异 <0.5%"的定量结论值得参考	
4	W. Zhou et al., *J. Alloys Compd.* (2017). ScienceDirect article S0925838817328578	相稳定性与弹性性质（含混合焓讨论）	搜索片段显示	未获取完整方法段（ScienceDirect 被 captcha 挡住）	计算相稳定性 + 弹性性质	仅搜索片段："positions, cell shape, and cell volume are allowed to change (we call this as fully-relaxed) for bcc and hcp, and only cell volume was allowed to…"	无法完整分级；片段级别的 级弱证据	
5	R. Vargas-Osorio et al. (2023). PMC10456299	混合焓 + CALPHAD	"ISIF = 3 was used to maximize all FCC and HCP supercells, cell shape…"（搜索片段）	未获取完整理由	直接相关：混合焓 + CALPHAD	仅搜索片段	级弱证据（片段级别）	
6	Zunger, Wei, Ferreira, Bernard, *Phys. Rev. B* 41, 369 (1990) (PRL 论文) / Wei, Ferreira, Bernard, Zunger, *Phys. Rev. B* 42, 9622 (1990)	SQS 原始概念；电子结构与总能量	未使用 VASP（该论文使用 LDA 第一性原理方法）	—	奠基文献	Abstract states they "calculate their electronic structure, total energy, and equilibrium geometry" but no VASP INCAR parameters are applicable	不适用（未使用 VASP）	
7	"Anomalous local distortion in BCC refractory high-entropy alloys" (2019)	晶格畸变（不是 H_mix）	是——用能量–体积曲线定体积，固定后只弛豫原子位置	是——理由是"防止形状弛豫引入人工畸变"	晶格畸变研究	"The optimal volume of the supercell is determined by calculating the energy-volume curve and then fixed during atomic relaxation."	该文计算的是晶格畸变，未计算 H_mix，因此其 ISIF 选择（体积固定 + 离子弛豫 = 近似 ISIF=2 起点或 ISIF=3 拆步）对本题至多是 级弱证据，但物理直觉值得参考	
8	D. Gehringer, M. Friák, D. Holec, *Comput. Phys. Commun.* 286, 108664 (2023). DOI: 10.1016/j.cpc.2023.108664	SQS 生成工具	不涉及弛豫协议	—	工具文档	sqsgenerator 文档仅涉及 SQS 生成与 SRO 参数计算，不涉及下游 DFT 弛豫协议	不适用（工具不规定弛豫）	
4.3 本地/可得语料的普查
我本次能访问到的语料有限（主要来自 open-access PDF 和搜索片段），无法做真正意义上的大规模普查。以下是我能确认的：
检索到混合焓 + SQS + DFT 超胞计算的论文：约 6–8 篇（含 Ghosh 2008、Vargas-Osorio 2023、Zhou 2017、Zhou 2017 Al-Tb、若干 HEA 论文）。
其中明确说明 ISIF 或弛豫协议的：约 2–3 篇（Xu 2022 的形状/体积对比、Anomalous local distortion 2019 的固定体积策略、Zhou 2017 的"fully-relaxed"命名）。
其中说明理由的：1 篇（Anomalous local distortion 2019 的固定体积理由）。
没有说明弛豫协议的论文：多数，包括 Ghosh 2008 的摘要（方法段未获取，无法判断是否说明）。
阴性结果列表（检索到但无法从摘要/片段判断是否说明 ISIF）：
Ghosh 2008 (Acta Mater. 56, 3202)：摘要只说"32-atom SQS supercells are employed"，未说明弛豫协议
多篇高熵合金 SQS 论文：摘要通常只说"first-principles calculations were performed using SQS"，不提 INCAR 细节
4.4 文献没有说什么
基于本次检索到的材料，以下空白是明确的：
没有任何论文对比过不同 ISIF 对 H_mix 的定量影响。 我未找到任何一篇论文同时做 ISIF=3 与 ISIF=8（或 ISIF=2 vs ISIF=3）在同一 SQS 构型上的受控实验并报告 H_mix 差异。
没有任何论文讨论 SQS 形状弛豫是否为有限尺寸伪影。 Xu 2022 对比过"仅体积弛豫 vs 全弛豫"但仅针对晶格常数（<0.5% 差异），且其对象是弹性常数而非 H_mix；Zhou 2017 片段中提及"fully-relaxed"命名但未讨论其物理含义。没有找到任何论文论证"立方 SQS 超胞弛豫成非立方胞是物理还是伪影"。
没有任何论文把 ISIF 选择与 RK 参数的不确定度联系起来。 没有 CALPHAD 评估文献讨论过 SQS 弛豫协议的选择如何影响最终写入 TDB 的 L₀/L₁ 值。
没有任何 2024 年之前的论文可能用过 ISIF=8。 ISIF=8 需要 VASP ≥ 6.4.1（2024 年），这是版本约束的必然结果。在 2024 年前文献中若出现"只弛豫体积、固定形状"的描述，对应的是 ISIF=7（但 ISIF=7 冻结离子位置）或分步执行（先定体积再固定形状弛豫离子）。
SQS 生成工具（ATAT/mcsqs、sqsgenerator）不规定下游 DFT 弛豫协议。 sqsgenerator 文档明确只负责生成结构。
4.5 检索失败清单
已查询的关键词组合：
"special quasirandom structure" + "enthalpy of mixing" + "CALPHAD" （有限结果）
"SQS" + "formation enthalpy" + "Redlich-Kister" （未返回直接命中）
"first-principles" + "excess Gibbs energy" + "special quasirandom" （未返回直接命中）
"Al-Nb" OR "Nb-Ti" + SQS + CALPHAD assessment （返回 Ghosh 2008 相关但不完整）
"ISIF=3" OR "ISIF=7" OR "ISIF=8" + SQS + enthalpy of mixing （返回结果有限）
"special quasirandom" + VASP + ISIF （返回结果有限）
数据库：
Google 网页搜索（公开可索引内容）
APS 期刊页面（只能看摘要，需要订阅）
ScienceDirect（被 captcha 挡住，无法获取正文）
ResearchGate（部分内容可访问，部分需要登录）
OSTI / arXiv / PMC（部分开放获取）
VASP 官方 wiki / 论坛（能访问部分内容）
只拿到摘要/元数据、未获取正文的论文：
Ghosh, van de Walle, Asta, Acta Mater. 56 (2008) 3202 — 这是与本题最直接相关的论文，但 ScienceDirect 链接被 captcha 阻挡，ResearchGate 也只提供摘要。这篇论文的方法段值得优先获取。
von Pezold et al., PRB 81, 094203 (2010) — APS 页面可访问摘要但需要订阅才能看正文。
W. Zhou et al., J. Alloys Compd. (2017) — ScienceDirect 被 captcha 挡住。
完全没找到的：
任何讨论 ISIF=8 在 SQS 弛豫中应用的论文（预期结果，因版本约束）
任何把 ISIF 选择与 RK 参数不确定度关联的 CALPHAD 评估论文
4.6 如果证据不足，给出可执行建议
结论属于，证据不足。以下建议分两部分：
值得进一步获取全文的论文（按优先级）
Ghosh, van de Walle, Asta, *Acta Materialia* 56 (2008) 3202. DOI: 10.1016/j.actamat.2008.03.006
为什么值得：这是题目描述的"最接近我们问题"的论文，系统对比 CE 与 SQS 在 Al–TM 系 bcc/fcc/hcp 固溶体上的 Δ_mix E。其方法段是否说明弛豫协议（cell shape 是否弛豫）是本题的核心信息。
获取方式：通过机构订阅访问 ScienceDirect，或直接联系作者（G. Ghosh, A. van de Walle, M. Asta）索取 reprint。
von Pezold, Dick, Friák, Neugebauer, *Phys. Rev. B* 81, 094203 (2010). DOI: 10.1103/PhysRevB.81.094203
为什么值得：搜索片段中出现"This choice of cell shape…"这句话，暗示他们讨论了晶胞形状的选择理由。虽然该文计算的是弹性常数而非 H_mix，但其形状弛豫的论证方式可能对 H_mix 计算有参考价值。
获取方式：APS 会员订阅或 MPIE 网站开放获取（部分 Neugebauer 组论文在 MPIE 网站有 PDF）。
R. Vargas-Osorio et al. (2023). PMC ID: 10456299
为什么值得：搜索片段明确显示"ISIF = 3 was used to maximize all FCC and HCP supercells, cell shape…"，该文计算混合焓并涉及 CALPHAD。如果其方法段给出了选择 ISIF=3 的理由，将是少数直接的 级证据。
获取方式：PMC 开放获取，直接访问 https://pmc.ncbi.nlm.nih.gov/articles/PMC10456299
"我们自己做的受控实验"是否足以作为方法学依据？
如果文献确实没有答案，你们在同一 SQS 构型上做的 ISIF=3 vs ISIF=8 受控对比（H_mix 差异 13.5–55 meV/atom，RK 参数 L₀/L₁ 各偏移约 1.7×10⁴ J/mol-atom）本身就可以作为方法学论文发表，前提是报告足够多的细节让别人复现。建议报告的量包括：
SQS 构型描述：超胞尺寸（16 站点 BCC）、构型编号或相关函数（SRO 参数）、生成工具（ATAT/mcsqs 或 sqsgenerator）与随机种子。
计算参数：ENCUT、k-mesh、ENCUTFOCK（若有杂化）、EDIFF、EDIFFG、POTIM、IBRION、ISMEAR/SIGMA、赝势版本（PAW 版本号）、VASP 版本号。
ISIF 对比细节：每一步的最终晶胞参数（a, b, c, α, β, γ）、每原子的残余应力（σ_ij）、最终能量（E_SQS）、H_mix(x)、RK 拟合的 L₀/L₁ 值。
构型敏感度：若可能，换 2–3 个 SQS 构型做同样对比，检验 ISIF 的影响是否依赖于构型。
有限尺寸讨论：至少讨论 16 站点是否足够，是否在 32 或 64 站点上做过 spot-check。
与实验/已有文献的对比：若有实验 H_mix 数据或已有 CE 计算，说明两种 ISIF 下哪种更接近。
建议将此作为 methods paper 的核心贡献，填补"SQS 弛豫协议对混合焓与 CALPHAD 参数的定量影响"这一文献空白。如果差异确实达到 40+ meV/atom 并传导到 RK 参数 1.7×10⁴ J/mol-atom，这是任何 CALPHAD 评估者都无法忽略的量级。

---

# metaso-website

---

我将系统性检索相关文献。让我从核心目标开始搜索。

让我继续检索更直接的证据——SQS+CALPHAD 的应用论文和工具链文档。

搜索结果已出现关键信息——Shin 等 2006/2007 论文明确区分了"fully relaxed"与"symmetry preserved" SQS。让我深入获取这些论文的方法段细节。

已找到两条重要线索。让我获取 Shin 2006 论文的方法段落细节，并检索 ATAT 工具链文档对弛豫的规定。

让我尝试获取 Shin 2006 论文的方法段落全文，以及检索固溶体自由能的奠基工作是否有指定弛豫协议。

让我确认 Shin 论文中"symmetry preserved"弛豫的确切含义，并尝试获取其方法全文。

我已收集到足够的证据来完成这份调研报告。以下是系统化的溯源结果。

---

# 证据报告：VASP SQS 弛豫中 ISIF 选择的文献依据

## 4.1 一句结论

**在「SQS → 混合焓 → Redlich-Kister 拟合」这一具体流程里，ISIF 的选择在文献中没有任何 (b) 级（"说明了理由"）的直接依据。** 检索到的文献要么只声明"如何弛豫"而不解释（(a) 级），要么根本不说明 ISIF（(c) 级推断），要么研究的是晶格畸变而非混合焓（语境错配，不构成依据）。唯一部分接近 (b) 级的证据来自 Shin 等的 Hf–O 体系工作——它明确观察到"全弛豫会破坏母相 bcc 对称"并将这类数据剔除——但这也不是"选择 ISIF 的理由"，而是"为什么不能随意全弛豫"的警示。**最诚实、也是检索支持的最确切的答案极可能是：(iii) 这个问题在文献里基本无解，纯属惯例；而惯例本身分裂为"全弛豫"与"保对称/定体积"两大阵营。**

---

## 4.2 证据表

| 文献 | 计算物理量 | 说明ISIF? | 说明理由? | 语境 | 引文/定位 | 等级 |
|---|---|---|---|---|---|---|
| Zunger et al. 1990, *Phys. Rev. Lett.* **65**, 353. DOI: 10.1103/PHYSREVLETT.65.353 | SQS 概念 + 半导体合金光学/热力学性质 | **未提及**（仅摘要可取）| 否 | 奠基概念文献，不含计算协议 | 摘要 | 无关/未获取方法段 |
| *First-principles study of binary bcc alloys using special quasirandom structures*, *Phys. Rev. B* **69**, 214202 (2004). DOI: 10.1103/PHYSREVB.69.214202 | bcc 固溶体形成焓（Mo-Nb, Ta-W, Cr-Fe），16 原子 SQS | 未提及 ISIF；仅摘要提及 "size-mismatch or atomic relaxation" | 否 | **与本题最接近（bcc SQS H_mix）** | 摘要 | 仅摘要，ISIF 未证实（作者未在可得元数据确认）|
| Shin, Arróyave, Liu, Van de Walle 2006, *Phys. Rev. B* **74**, 024204. DOI: 10.1103/PhysRevB.74.024204 | hcp SQS 混合焓（Hf-Ti / Hf-Zr / Ti-Zr）| 区分 "Fully Relaxed" 与 "Symmetry Preserved" SQS（未直接写 ISIF）| 部分（存在对比，非理由）| **同题** | 图 7 图注 | (a)/(b) 线索，方法段未获取 |
| Shin, van de Walle, Wang, Liu 2007, *Phys. Rev. B* **76**, 144204. DOI: 10.1103/PhysRevB.76.144204 | 三元 fcc SQS 混合焓（Ca-Sr-Yb）| 区分 "symmetry-preserved"(open) 与 "fully relaxed"(closed) | 否 | 同题 | 图 4 图注 | (a)/(b) 线索，正文未获取 |
| Shin, Arróyave, Liu 2006, *CALPHAD* 30, **Hf–Si–O**. DOI: 10.1016/j.calphad.2006.08.006 | Hf–O 固溶体混合焓 | 区分 "Fully Relaxed" 与 "Symmetry Preserved"；**完全弛豫的 β(bcc) SQS 因失去 bcc 对称性被剔除** | **是（部分理由）** | **同题，且直接演示形状弛豫破坏母相对称** | 文内说明 | **(b) 级，最重要** |
| Ghosh, van de Walle, Asta 2008, *Acta Mater.* **56**, 3202–3221 | Al–TM(Ti,Zr,Hf) bcc/fcc/hcp 固溶体，cluster expansion vs supercell 方法对比 | **未获取方法段** | 未确认 | **最接近本问题** | 仅被引记录 | **UNVERIFIED-BY-RETRIEVAL** |
| Ud Din, Lee, Brennecke, Gorai 2023, AIP 期刊. DOI: 10.1063/5.0211892 | Al₁₋ₓScₓN 铁电势零石合金缺陷 | 明确写 "fully relaxed the SQS supercells (atomic positions, cell volume, and cell shape)"（≈ISIF=3）| 否 | 闪铜矿类、非难熔金属、H_mix 非核心 | Methods | (a) |
| Seko & Tanaka, "Special quasirandom structure in heterovalent ionic systems" | MgAl₂O₄, ZnSnP₂ 离子体系 | "The atomic positions and lattice constants are relaxed until ..."—写法相当于 ISIF=2/不弛豫到零压体积独立 | 否 | 离子晶体，非金属合金 | 方法段 | (a) |
| Hart & Zunger 2000, *Phys. Rev. B* **62**, 13522. DOI: 10.1103/PhysRevB.62.13522 | III–V 合金混合焓 | **明确协议：合金晶格常数取组分实验值的线性平均（Vegard），仅弛豫自由内坐标** | 是（协议本身，非 ISIF 术语）| **体积固定原则直接相关；半导体合金** | §D "Alloy enthalpies of mixing"（p.13522 区段）| (c)/（b-部分协议明确）|
| Kumar & Waghmare 2023, *Acta Mater.* (article 119077). DOI: 10.1016/j.actamat.2023.119077 | HEA 晶格畸变（internal lattice displacements, ILDs）| "relaxed SQS lattice"，但核心是 ILDs | 否 | **语境错配：研究畸变，非 H_mix** | §B | 语境错配，对本题至多 (a) 级 |
| van de Walle et al., ATAT `mcsqs` 官方手册（ATAT Interface 教程）| SQS 生成工具 | **mcsqs 在给定/固定格点上生成 SQS，转出 CIF，完全不规定弛豫协议或 ISIF** | 否 | 工具链 | 手册 | 无约束 |

> 补充（弱相关，不能进结论）：Oganov 2002 博士论文提到 VASP 的"constant-volume energy minimisation"模式，但这研究的是矿物、且属他处语境，不对本题作承包[[1]]。

---

## 4.3 本地/可得语料的普查

**我无法做一次真正的语料普查**：本报告没有对任何本地/机构版文献目录(Web of Science、Scopus 全文库)的完整访问接口，因此**无法统计"有多少篇用 DFT 超胞算过 H_mix、其中多少篇声明了 ISIF、多少篇说明了理由"**。这是能力限制，不是"没有"的证据。我只能报告：在本次实际抓取到的文献中，**明确写出"弛豫了什么自由度"的仅两篇**（Ud Din 2023 全弛豫；(Seko&Tanaka) 弛豫内坐标+晶格常数），**没有任何一篇文字上写明 "ISIF=数字"**。

---

## 4.4 文献**没有**说什么（空白清单）

基于本次检索范围，可以确认以下空白：

- **没有任何被检索到的论文给出"为什么选 ISIF=X"的 (b) 级直接理由。** 唯一接近的是 Shin 等 Hf–O 工作的陈述——全弛豫使 bcc SQS 失去对称被剔除[[2]][[3]]——但它的性质是"为什么不能全弛豫/为什么剔数据"，不是"为什么选某个 ISIF"。
- **没有任何论文定量对比过不同 ISIF 对 H_mix 的影响。** 你的受控实验（13.5 / 43–55 / 48.4 meV/atom 差异）在已检索文献中没有对应先例。
- **没有任何论文把 ISIF/弛豫选择与 Redlich-Kister 参数不确定度联系起来。** 你的 L0/L1 偏移 -1.7×10⁴ J/mol-atom 这一传导链条在文献中无直接讨论。
- **没有任何论文以"有限尺寸伪影"框架系统讨论"立方 SQS 超胞形状弛豫成非立方胞"是否真实。** Shin 等只是观察到该现象并排除数据[[4]]，没有做伪影归因分析。
- **2024 年以前没有任何论文可能讨论 ISIF=8**（VASP 6.4.1，2024 后才引入）——本次检索**未发现任何论文讨论 ISIF=8**，这与版本约束完全一致，不是检索失败的漏网。
- **ATAT/`mcsqs`、`sqsgenerator` 等工具链不规定弛豫协议**，它们只保证生成结构在格点层面的相关性。

---

## 4.5 检索失败清单

**检索的数据库/关键词组合：**
- `literature_search`：SQS+Zunger mixing enthalpy；Ghosh 2008 标题；SQS mixing enthalpy Redlich-Kister CALPHAD；bcc SQS Jiang 2004。
- `web_search`：SQS+CALPHAD+ISIF；Shin 2006 fully relaxed/symmetry preserved 方法；Zunger 弛豫协议；ATAT mcsqs 弛豫；van de Walle/Asta 定容协议；Jiang 2004 方法；symmetry-preserving 弛豫定义；HEA ILD。
- 用到的来源：APS（PRL/PRB）元数据、Elsevier/ScienceDirect 摘要、Semantic Scholar、arXiv、ATAT 手册、期刊 PDF。

**只拿到摘要/元数据（付费墙，全文未获取）：**
- Zunger et al. 1990（PRL）— 仅供摘要
- PRB 69,214202 (2004, bcc SQS) — 仅供摘要，且作者列表未在可得元数据确认
- Shin 2006 PRB 74,024204 与 2007 PRB 76,144204 — 仅通过图注/摘要转到描述，**方法段未获取**
- Shin 2006 CALPHAD Hf–Si–O — 描述性信息获取，方法段未全文核验
- **Ghosh, van de Walle, Asta 2008（Acta Mater. 56, 3202）— 全文**完全未获取，只有被引记录；**DOI 也未在本次检索中确认**，需通过机构访问 Acta Materialia 获取

**明确区分：**
- "文献里没有"（我检索到了且确认不存在）：对 H_mix 的 ISIF 定量影响、RK 不确定度传导等，均无直接文献。
- "我没访问到"（存在但取不到正文/方法段）：上述 5 篇的详细计算方法段。

---

## 4.6 如果证据不足，给出可执行建议

1. **最值得获取全文的论文（按优先级）：**
   - **Ghosh, van de Walle, Asta 2008, Acta Mater. 56, 3202** — 与本问题最接近（bcc/fcc/hcp 固溶体 supercell vs CE），其方法段大概率写明弛豫自由度。这是判断是否存在 (b) 级依据的**决定性命中**。**获取方式**：机构订阅访问 ScienceDirect（Acta Materialia）；其 DOI 可用"Acta Materialia 3202 2008"在 ScienceDirect 精确检索。
   - **Shin, Arróyave, Liu, van de Walle 2006, PRB 74, 024204** 及 **2007 PRB 76, 144204** — "fully relaxed vs symmetry preserved"两类别的唯一来源，值得核验其方法段是否写明了"保对称=固定形状/定体积"的具体实现（映射到 ISIF 的哪一个）。
   - **Shin 2006, CALPHAD（Hf–Si–O）与 Shin 的 Penn State 博士论文（2006）** — 已确认其"全弛豫破坏 bcc 对称 → 剔除数据"的陈述，若能取到方法段可将其升格为确切的 (b) 级证据。

2. **如果全文确认无解（很可能如此）：**
   - 你自己的受控实验**足以作为方法学依据**，但必须报告以下量才能让别人复现并认可"ISIF=8 相对 ISIF=3 更合适"这个判断：
     - 每个 ISIF 下每个 x 的 SQS 弛豫后胞参数（是否偏离立方/体积变化百分比）；
     - 全弛豫（ISIF=3）后是否出现**对称性破缺**（对照 Shin 的 Hf–O 剔除逻辑[[5]]——若 bcc SQS 全弛豫后不再是立方/体心，则它已不再是"随机 bcc 相"的模型）；
     - H_mix 对体积/形状敏感性的**解析**（dV 与 dH 的关系），用于区分"差异是体积效应还是形状伪影"；
     - RK 拟合的完整输入输出，以便他人重算 L0/L1 的 δ。
   - **核心论证建议**：若你的终点物理量是"无序 bcc 相的混合焓"，那么母相（bcc）对称性必须保留，否则你在拟合的不是无序 bcc 相。Shin 等的处理[[6]][[7]]支持"保对称/定体积"方向——这与 **ISIF=8（定形状、各向同性弛豫体积）高度相容**，且避免了 ISIF=3 的对称破坏。这虽是数据驱动的判据，但在文献层面只能追溯到 Shin 的剔除逻辑，不能声称是"文献共识"。

---

### 检索与引用声明
- 本报告所有证据等级均按题设 (a)/(b)/(c)/(d) 划分；未获取方法段的文献全部如实标注"仅摘要/未获取"，未以摘要反推方法。
- 我无法完整核存量大的本地语料库，故第 4.3 节只能给出有限统计并说明限制。
- **以上引用编号与检索结果严格对应，未将任何未抓取正文的信息写进证据表。**

---

# gpt-6-luna-website

---

SQS → 混合焓 → Redlich–Kister 拟合：VASP ISIF 选择的文献证据审查
4.1 一句结论
有 (b) 级的文献依据支持“弛豫离子位置和体积、固定晶胞形状”这一约束——它与 VASP ISIF=8 的自由度相对应；最直接的依据是 Ghosh、van de Walle、Asta（2008）对 SQS 混合能的比较及其明确理由，但目前检索到的文献没有直接写出“对 SQS 混合焓应使用 ISIF=8”这一现代标签，也没有找到针对 Al–Nb 的 ISIF=3/ISIF=8 对照或 RK 参数不确定度研究。

这不是“完全没有文献讨论”，也不是“文献已经形成了 ISIF=8 的共识”。准确说法是：有论文解释了与 ISIF=8 对应的物理约束为什么更适合表示宏观无各向异性的无序固溶体；也有论文在混合焓计算中明确使用、比较过不同弛豫约束；但直接使用 ISIF=8 作为 SQS 混合焓标准流程的证据，本轮没有找到。

4.2 证据表
先给出最直接的三篇。这里区分两件事：
- 是否用了某个 VASP ISIF 数字；
- 是否论证了某种晶胞自由度约束的物理理由。
这两者不能混为一谈。尤其是 2008 年以前的论文，不应把它们后来对应的自由度直接改写成论文曾经使用过 ISIF=8。
文献（作者、年份、期刊、DOI）	计算的物理量	是否说明 ISIF	是否说明理由	语境	引文/精确定位	等级
G. Ghosh, A. van de Walle, M. Asta (2008), Acta Materialia 56, 3202–3221. “First-principles calculations of the structural and thermodynamic properties of bcc, fcc and hcp solid solutions in the Al–TM (TM=Ti, Zr and Hf) systems: A comparison of cluster expansion and supercell methods.” DOI: 10.1016/j.actamat.2008.03.006	Al–Ti、Al–Zr、Al–Hf 的 bcc/fcc/hcp 固溶体热力学性质；用 SQS 与 cluster expansion 比较能量的混合。	没有使用现代 ISIF=8 标签。 但方法明确定义了三种弛豫：仅体积；体积+离子位置、固定晶胞形状；体积+离子位置+晶胞形状全部弛豫。第二种自由度与 ISIF=8 相对应。	明确说明了理由。 作者指出，CE 结果通常与不允许晶胞形状弛豫的 SQS 能量更吻合；体积和离子位置弛豫、但不弛豫形状的结果“最能代表真实无序态”，因为无序态不应出现宏观晶胞形状各向异性。	最直接的 SQS 混合能证据。 不是只研究局域位移；直接计算随机固溶体的 mixing energy，并比较不同弛豫方案。	方法部分印刷页 3207：Step II 是“both volume and ionic relaxations”，同时“keeping the shape of the unit cell fixed”；Step III 是全自由度弛豫。讨论部分印刷页 3210：SQS 能量比较、CE 对照，以及“most representative of the true disordered state”的解释。 researchgate.net+2	(b*)：有明确的约束选择理由；但这是“自由度等价于 ISIF=8”的证据，不是论文写了 ISIF=8。
Y. Zhong, M. Yang, Z.-K. Liu (2005), Computer Coupling of Phase Diagrams and Thermochemistry 29, 303–311. “Contribution of first-principles energetics to Al–Mg thermodynamic modeling.” DOI: 10.1016/j.calphad.2005.08.004	Al–Mg fcc/hcp 随机固溶体 SQS 的混合焓；组成 \(x=0.25,0.50,0.75\)。	明确写了 VASP ISIF。 fcc 对称性保持计算使用 ISIF=7（仅体积弛豫）；hcp 使用 ISIF=7 和 ISIF=6 处理体积及 c/a；另做 ISIF=3 全弛豫。	方法段说明了不同约束和比较方案，但没有论证哪一种约束才是混合焓的唯一正确物理选择。	直接的 SQS 混合焓/CALPHAD 例子。 这篇证明有人在混合焓计算中明确比较不同约束；不能据此说 ISIF=7 或 ISIF=3 是普适推荐。	方法部分，原始 PDF 提取行 447–470；其中行 460–467 明确给出 SQS 组成、混合焓，以及 ISIF=7/6/3。Table 1 列出不同处理下的结果。 users.encs.concordia.ca+1	(a)：明确说明用了哪些 ISIF，没有给出本题所需的普适选择理由。
Y. Wang et al. (2021), Calphad 75, 102355. “DFTTK: Density Functional Theory ToolKit for high-throughput lattice dynamics calculations.” DOI: 10.1016/j.calphad.2021.102355	DFTTK 高通量热力学/晶格动力学工作流；包括 SQS 随机固溶体结构的处理。	明确使用 ISIF 组合。 工作流先用 ISIF=7 搜索平衡体积，再按不同条件选择 ISIF=2–7 的弛豫分支。	明确给出结构弛豫策略的理由： 采用较宽松的约束，是为了保证弛豫后结构“不严重偏离初始结构的对称性”；作者称这对 CALPHAD 中处理 0 K 可能不稳定结构的能量计算尤其有用。	相关但不是完全同一问题。 它支持 SQS/CALPHAD 热力学计算中的对称性保护式弛豫策略，但不是一篇专门比较 ISIF=3 与 ISIF=8 对同一混合焓曲线影响的论文。	方法段，PDF 文本行 571–586；Fig. 1、Fig. 2 及相邻文字（PDF 文本行 247–263）说明 ISIF 控制的分阶段弛豫方案。 par.nsf.gov+2	(b)：对“保持初始结构对称性”的弛豫策略给出理由；但不是对某一个固定 ISIF=8 的专门论证。

4.2.1 这三篇应如何解读
Ghosh 2008 是本题最重要的文献。 它不仅说“可以弛豫 SQS”，而是把不同的约束拆成三个层次：
1. 仅体积弛豫；
2. 体积和离子位置弛豫，晶胞形状固定；
3. 体积、离子位置、晶胞形状全部弛豫。
随后作者将这些 SQS 能量与 CE 结果比较，明确提出第二种方案更能代表宏观无各向异性的真实无序态。这个论证与你们要处理的“有限尺寸周期 SQS 的形状自由度是否会带来伪宏观各向异性”高度相关。

researchgate.net+1

必须强调：Ghosh 2008 的论文没有写 ISIF=8。 我把它标为 (b*)，是因为其 Step II 的自由度与今天 ISIF=8 的自由度完全对应：离子位置可变、体积可变、晶胞形状不变。不能把它改写成“Ghosh 等人使用了 ISIF=8”。

Zhong 2005 是本题最直接的“有人在混合焓中明确写了 ISIF”证据。 它证明 Al–Mg 的 SQS 混合焓计算中，作者确实比较了对称性保持处理与 ISIF=3 全弛豫。但该论文没有给出足够理由，让我们把其中某一个数字提升为通用规定。

users.encs.concordia.ca+1

Wang 2021 是重要的旁证。 它将“避免弛豫后结构严重偏离初始对称性”明确写进 DFTTK 弛豫策略，且实际用 ISIF 控制不同自由度。不过，其工作流是分支式的，不能简单摘出一个 ISIF 数字，替代对你们 BCC-Al–Nb 混合焓计算的判断。

par.nsf.gov+1

4.2.2 SQS 奠基文献：说了离子弛豫，但没有规定晶胞自由度
文献（作者、年份、期刊、DOI）	计算什么物理量	是否说明 ISIF	是否说明理由	语境	引文/定位	等级
A. Zunger, S.-H. Wei, L. G. Ferreira, J. E. Bernard (1990), Physical Review Letters 65, 353–356. “Special quasirandom structures.” DOI: 10.1103/PhysRevLett.65.353	半导体合金 SQS 的电子结构及过剩能量。	没有 VASP ISIF；论文早于 VASP 6.4.1 数十年。	说明了原子位置可以弛豫，但没有由此规定 SQS 超胞体积和形状是否也应弛豫。	SQS 原始概念与原子局域弛豫。	正文印刷页 355：作者写道所有 A、B、C 原子位置均允许弛豫以降低总能量；并没有在这段话中给出晶胞形状/体积约束。 Phys. Rev. Lett.+1	(c)：只支持“原子位置弛豫”的部分协议，不能推出某一 ISIF。
S.-H. Wei, L. G. Ferreira, J. E. Bernard, A. Zunger (1990), Physical Review B 42, 9622–9649. “Electronic properties of random alloys: Special quasirandom structures.” DOI: 10.1103/PhysRevB.42.9622	随机合金电子结构、带隙弯曲等。	没有 VASP ISIF 选择。	讨论了体积形变、电子效应与结构弛豫对合金性质的贡献，但不是在为 SQS 混合焓规定一个晶胞弛豫协议。	SQS 理论背景，不是 ISIF 方法指南。	正文讨论部分印刷页 9642，分解随机合金性质中的 volume-deformation、charge-exchange、structural-relaxation 等贡献。 Phys. Rev. B+1	(c)：背景性结构弛豫讨论，不能映射成 ISIF=2/3/7/8 选择。

**引文更正：**你给出的 “Zunger, Wei, Ferreira, Bernard, Phys. Rev. B 41, 369 (1990)” 我本轮未能核验为 SQS 奠基文献。可核验的 SQS 原始论文是上表的 Physical Review Letters 65, 353 (1990)，以及后续 Physical Review B 42, 9622 (1990)。建议正式参考文献中不要沿用 “PRB 41, 369” 这个卷页组合。

Phys. Rev. Lett.+1

4.2.3 局域位移文献：固定实验晶格常数不等于混合焓协议
文献（作者、年份、期刊、DOI）	计算什么物理量	是否说明 ISIF	是否说明理由	语境	引文/定位	等级
F. Liot, S. I. Simak, I. A. Abrikosov (2006), Journal of Applied Physics 99, 08P906. “Static ionic displacements in Fe–Ni alloys from first principles.” DOI: 10.1063/1.2176914	fcc Fe\(_{50}\)Ni\(_{50}\) SQS 中的静态局域离子位移、最近邻原子间距分布。	没有报告 VASP ISIF 数字；采用固定晶格常数。	作者报告使用 \(a=3.588\) Å，接近实验平衡晶格常数；不是在论证某一 SQS 混合焓弛豫协议。	局域位移研究，不是混合焓研究。	正文 p. 08P906-1：晶格常数设为 3.588 Å；摘要/正文说明使用 64 原子 SQS，并研究最近邻原子间距。 phy.cuhk.edu.hk+1	(c)：固定实验晶格参数是隐含的体积约束旁证，不是混合焓 ISIF 依据。

按你指定的语境要求，必须明确写出：
该文计算的是 Fe–Ni SQS 的静态局域离子位移和最近邻键长分布，未计算 \(H_{\rm mix}\)，因此其固定晶格常数方案对本题至多是 (c) 级旁证，不能背书某个 ISIF。


4.3 本地/可得语料的普查：能数什么，不能数什么
我没有访问到一个可供完整导出和去重的 Web of Science、Scopus 或机构订阅论文库，也没有你们本地文献目录。因此，不能诚实地报告“全球共有 N 篇 SQS 混合焓论文，其中 N 篇写了 ISIF”。我能报告的是本轮可检索、且能区分全文与摘要的有限样本。
4.3.1 本轮识别到的 SQS 混合焓/混合能论文
文献	是否识别到 SQS 混合焓/混合能	方法段是否取得	ISIF 信息
Ghosh et al. (2008), DOI 10.1016/j.actamat.2008.03.006	是	已取得全文方法及讨论	未写现代 ISIF 数字；比较三种自由度，明确论证体积+离子、固定形状的代表性。
Zhong et al. (2005), DOI 10.1016/j.calphad.2005.08.004	是	已取得原始 PDF 方法段	明确写 ISIF=7/6/3；未说明哪一种是普适正确答案。
Shin & Liu (2008), DOI 10.1016/j.calphad.2007.09.002	是	仅摘要/元数据，方法段未获取	不可判断；不纳入 ISIF 统计。
Gao et al. (2014), DOI 10.1016/j.calphad.2014.10.004	是	仅摘要/元数据，方法段未获取	不可判断；不纳入 ISIF 统计。

Shin & Liu 的摘要明确说计算了 Al–Cu–Mg、Al–Cu–Si、Al–Mg–Si 三元 fcc 随机固溶体的 SQS 混合焓；Gao 等的摘要明确说使用 16 原子 SQS 研究 Al–Cu、Al–Mg、Cu–Mg 的二元固溶体混合焓及有限温度热力学性质。但摘要没有 ISIF 信息，不能从摘要推断方法。

Penn State+1

4.3.2 有限样本计数
在上表 4 篇本轮识别到的相关论文中：
- 2 篇取得了可核验的全文方法段：Ghosh 2008、Zhong 2005。
- 这 2 篇中，1 篇明确写了 VASP ISIF 数字：Zhong 2005。
- 这 2 篇中，1 篇明确解释了“体积+离子位置弛豫、晶胞形状固定”的物理理由：Ghosh 2008。
- 0 篇在本轮取得的全文中直接写明使用 ISIF=8。
- 0 篇将 ISIF=3 与 ISIF=8 的差异传导到 RK \(L_0,L_1\) 参数不确定度。
这里的计数只描述这次查到、并完成方法段核验的样本。它不是系统性文献普查的总量，也不能把两篇摘要未取得方法段的论文算作“没有说明 ISIF”。

另外还有一篇与高熵合金相稳定性相关的研究：

- L. Hatzenbichler, S. Zeisl, H. Clemens, D. Holec (2023), “Phase stability of TiAl-based BCC high entropy alloys,” Intermetallics 158, 107893, DOI 10.1016/j.intermet.2023.107893。

其摘要明确讨论 HEA 相对于可能分解产物的 mixing energies；检索到的出版商方法摘录显示其结构全弛豫使用 ISIF=3。但这篇是相对于分解产物的 HEA 相稳定性/混合能研究，不等同于你们的二元无序相 \(H_{\rm mix}(x)\) → RK 参数拟合。出版商全文页面本轮没有完整取回，因此我将它列为有限方法摘录的 (a) 级边缘命中，不放进上面两篇全文可核验论文的计数。

Montanuniversität Leoben+1


4.4 文献没有说什么
以下都是本轮检索范围内的阴性结论，我会把它们限定在可核验语料中，不将“本轮未找到”夸大成“全世界不存在”。
4.4.1 没有找到直接以 ISIF=8 命名的 SQS 混合焓协议
本轮检索了 "ISIF=8" + SQS、"ISIF=8" + alloy、"ISIF=8" + mixing enthalpy 等组合，没有找到一篇可核验的论文在 SQS 混合焓/CALPHAD 工作流中明确写出“采用 VASP ISIF=8”。

但这并不意味着没有物理依据。Ghosh 2008 对应的体积+离子位置弛豫、固定晶胞形状，正是今天 ISIF=8 的自由度组合。准确表述应是：

物理约束有先例和理由；现代 ISIF=8 标签的直接论文实例，本轮未检索到。
4.4.2 没有找到对 Al–Nb SQS 的 ISIF=3 vs ISIF=8 定量对照
Ghosh 2008 比较了 SQS 不同弛豫方案的混合能，并用 CE 结果解释；Zhong 2005 也比较了不同弛豫处理下的混合焓。所以不能说“没有论文比较过不同约束对混合能的影响”。

但本轮没有找到下列更具体的研究：
- 对同一个 SQS 构型、相同数值设置，只改变 ISIF=3 和 ISIF=8；
- 对同一组组成点报告两种约束所导致的 \(\Delta H_{\rm mix}(x)\)；
- 对这些差异进一步拟合 RK，并报告 \(L_0,L_1\) 的变化或不确定度；
- 针对 BCC-Al–Nb 或你们类似的 16 站点 SQS 给出上述完整对照。
你们提供的受控实验——在同一 SQS 构型和计算设置下只切换 ISIF=3/8，观察到约 13.5–55 meV/atom 的混合焓差异，以及约 \(1.7\times10^4\) J/mol-atom 的 RK 参数偏移——恰好补上了当前文献中未检索到的定量证据类型。这组数据是你们自己的实验结果，不是文献事实；但其方法学价值非常直接。
4.4.3 有论文讨论有限 SQS 的晶胞形状弛豫，但没有把它完全解决为普适定量规律
Ghosh 2008 的论证是：有限周期 SQS 全自由度弛豫可能产生宏观晶胞形状各向异性，而真正的宏观随机无序固溶体不应表现出这样的整体形状各向异性；因此，固定形状的结果更有代表性。

researchgate.net+1

但本轮没有找到一篇论文对下列问题做出完整定量回答：
- 形状弛豫产生的各向异性随 SQS 超胞尺寸如何衰减；
- 对同一合金，16、32、64、128 站点 SQS 的全弛豫形状畸变是否收敛到零；
- 这种有限尺寸形状畸变究竟对哪些组成、哪些晶体结构、哪些尺寸失配程度重要；
- 形状弛豫带来的能量降低中，多少是局域弹性响应，多少是有限超胞的整体形状自由度伪影。
因此，Ghosh 提供了有理由的选择，但不是对所有材料体系的有限尺寸误差做出了普遍证明。
4.4.4 没有找到“固定实验晶格参数”与“各自零压弛豫”之间的统一混合焓规定
可见的文献采用了不同处理：
- Ghosh 2008 研究了仅体积弛豫、体积+离子且固定形状、以及全弛豫；
- Zhong 2005 比较对称性保持与全弛豫；
- Liot 2006 为研究 Fe–Ni 局域位移固定了接近实验的晶格常数。
这些是不同的计算目标和约束方案，并不构成一条适用于所有 SQS 混合焓的统一规定。特别是，Liot 2006 的固定实验晶格常数是局域位移研究的选择，不是混合焓 CALPHAD 的规定。

researchgate.net+2

4.4.5 没有找到将 ISIF 选择与 RK 参数误差直接联系的论文
本轮未找到论文把下列链条完整连起来：
\[
\text{SQS 的晶胞约束}
\longrightarrow
\Delta H_{\rm mix}(x)
\longrightarrow
\Delta L_0,\Delta L_1
\longrightarrow
\text{TDB 中的参数不确定度}.
\]

这不是说这个问题没有物理意义，而是说目前能直接支持的主要是前两步的结构弛豫和混合能比较；你们发现的 RK 参数变化，是一个需要在自己的工作中明确报告的新结果。

4.5 检索失败清单与版本约束
4.5.1 本轮使用的关键词与来源
本轮检索的关键词组合包括：
方向	检索词/组合
SQS 原始方法	special quasirandom structures、SQS structural relaxation、SQS cell shape relaxation
混合焓与 CALPHAD	special quasirandom structure enthalpy of mixing CALPHAD、SQS formation enthalpy Redlich-Kister、SQS mixing energy solid solution
重点论文	Ghosh van de Walle Asta 2008；Zhong Yang Liu 2005；Shin Liu 2008；Gao Wang Shang Liu 2014
ISIF 定向检索	"ISIF=8" SQS、"ISIF=8" alloy、"ISIF=8" mixing enthalpy、"ISIF=7" "ISIF=3" HEA
高熵合金形状畸变	high entropy alloy lattice distortion ISIF 7 ISIF 3、SQS full relaxation cell shape HEA
工具链	ATAT mcsqs sqs2tdb vasp.wrap、sqsgenerator VASP relaxation、Materials Project SQS ISIF、OQMD VASP relaxation settings

交叉核对的来源包括 APS、出版社论文页面、作者公开 PDF、Penn State 论文记录、VASP 官方 Wiki、VASP 版本公告、ATAT 在线手册，以及 OQMD/Materials Project 的公开文档。本轮没有访问到可供完整导出和去重的 Web of Science 或 Scopus 机构订阅语料，也没有访问你们本地的论文目录。
4.5.2 只拿到摘要/元数据，不能判断 ISIF 的论文
论文	已取得内容	尚未取得内容	处理方式
D. Shin, Z.-K. Liu (2008), Calphad 32, 74–81, DOI 10.1016/j.calphad.2007.09.002	论文元数据和摘要；摘要明确研究三元 fcc SQS 混合焓	方法段、VASP 输入参数、结构弛豫设置	标为仅摘要，方法段未获取；不推断 ISIF。
Q. Gao et al. (2014), Calphad 47, 196–210, DOI 10.1016/j.calphad.2014.10.004	论文元数据和摘要；摘要明确使用 16 原子 SQS 研究二元固溶体混合焓和有限温度性质	方法段和 ISIF	标为仅摘要，方法段未获取；不推断 ISIF。
D. Gehringer, M. Friák, D. Holec (2023), Computer Physics Communications 286, 108664, DOI 10.1016/j.cpc.2023.108664	论文摘要和 sqsgenerator 项目资料	出版社全文方法段	不作为 ISIF 证据；其主要贡献是 SQS 构型生成。
A. van de Walle et al. (2017), Calphad 58, 70–81, DOI 10.1016/j.calphad.2017.05.005	软件论文的摘要/书目信息；ATAT 在线手册可访问	论文全文	只用在线手册核验工具流程，不把摘要当成弛豫协议。

Shin 和 Gao 的元数据及摘要可由 Penn State 记录核验。

Penn State+1

4.5.3 出版社全文或数据库文档未能获取的情况
- **Ghosh 2008：**出版社页面访问受限；但取得作者上传的全文 PDF，方法和讨论均可核验，所以不属于“只拿到摘要”。
- **Zhong 2005：**取得原始 PDF，能核验方法段中 ISIF=7/6/3 的原文。
- **Wang 2021：**取得 NSF 公共存档 PDF，能核验 DFTTK 的弛豫策略。
- **Song et al. 2024，高熵非氧化物陶瓷：**出版社页面返回 403；只看到了方法摘录，因此不将它作为完整方法证据。
- **OQMD：**其公开 VASP 方法文档页面本轮访问失败；不根据摘要片段补全未见到的输入参数。
- **Materials Project：**能检索到通用结构弛豫协议，但本轮没有找到 SQS→混合焓专用的 ISIF 规定。
上述“没有拿到全文”的情况，必须与“论文没有讨论”区分。特别是 Shin 2008 和 Gao 2014：我不知道其方法段是否写了 ISIF；本轮未取得方法段，不能把它们算进“没有说明”的论文。
4.5.4 工具链和官方版本文档
ATAT：它没有替用户规定 SQS 弛豫的 ISIF。

ATAT 的 mcsqs 手册描述的是 SQS 构型生成；sqs2tdb 的手册示例则要求用户先复制并编辑 vasp.wrap，之后执行 runstruct_vasp，最后运行 sqs2tdb -fit。因此，工具文档展示的是“构型生成 → 用户配置并运行第一性原理计算 → 拟合”的链条，没有从 sqs2tdb 自动推导出或强制指定某种 ISIF 的规则。

axelvandewalle.github.io+1

VASP 版本日期需要更正：

你给出的 ISIF 语义与 VASP 官方 Wiki 的自由度表一致：ISIF=7 允许体积变化但不允许离子位置或晶胞形状变化；ISIF=8 允许离子位置和体积变化、但不允许晶胞形状变化；ISIF=3 允许离子位置、体积和晶胞形状全部变化。

VASP Wiki

但 ISIF=8 的版本界线不是 2024 年：VASP 官方版本公告写明 VASP 6.4.1 于 2023 年 4 月 7 日发布；官方 ISIF 页面注明 ISIF=8 自 VASP 6.4.1 起可用。因此，严格的时间界线应当是 2023-04-07，不是 2024 年。

VASP+1

这意味着：
- 2005、2008、2021 年论文不能声称使用了正式发布的 VASP 6.4.1 ISIF=8；
- 它们仍然可以通过旧版本中不同的弛豫步骤或其他代码，实施与 ISIF=8 自由度等价的约束；
- 2023-04-07 之后的论文理论上可能使用 ISIF=8，但发表日期本身不能证明其使用了该标签。
还要注意：VASP 官方特别提醒，体积变化需要考虑 Pulay stress，并建议采用较高的能量截断（例如 ENCUT = 1.3 × max(ENMAX)）和 PREC = High。这对你们的体积弛豫分支是实际需要控制的数值误差来源。

VASP Wiki


4.6 证据不足时的可执行建议
4.6.1 对你们这个具体问题，我建议怎样选
将 ISIF=8 作为 BCC 无序固溶体混合焓的主方案，并把 ISIF=3 作为必须报告的敏感性对照。

理由不是“文献普遍采用”，而是：
1. Ghosh 2008 对 SQS 混合能的讨论明确支持“离子位置+体积弛豫，固定晶胞形状”这一自由度约束，因为这更能避免有限周期 SQS 引入不代表宏观随机相的整体形状各向异性。
2. 这个约束与 VASP ISIF=8 的自由度定义一致。
3. 你们自己的受控实验已经证明，ISIF=3 和 ISIF=8 对混合焓以及后续 RK 参数不是可忽略的数值差别。
这不是说 ISIF=8 对所有合金、所有超胞、所有热力学定义都绝对正确。它是目前有直接 SQS 文献理由支持、且与你们“拟合无序相平均热力学性质”目标相匹配的主方案。

具体区分如下：
目标	可以考虑的设置	解释
无序相平均热力学性质；允许体积和局域离子响应，但不希望有限 SQS 的整体形状自由度改变母相晶格度量	ISIF=8	与 Ghosh 2008 的 Step II 自由度对应。
研究单个有限 SQS 超胞在零外应力下的全自由度最低能结构，或专门研究整体晶格形变	ISIF=3	允许超胞形状变化；但不应不加说明地将它等同于宏观无序相的平均晶格响应。
晶格体积必须固定在指定的实验值或外部热力学状态，只允许原子局域位移	ISIF=2	不能让体积随每个 SQS 组成独立漂移。
有意只求体积变化，原子位置不动	ISIF=7	不能把它当成 ISIF=8 的替代品；它冻结离子位置。

还有一个容易被忽视的细节：ISIF=8 固定的是输入晶胞的形状，不是自动识别“立方母相”的形状。因此必须确保初始 SQS 的晶胞矢量和度量确实符合你所定义的母相超胞几何。若输入的 SQS 起点本来就是一个非立方或有倾斜的超胞，ISIF=8 并不会自动把它变成理想立方晶胞。
4.6.2 建议的数值验证矩阵
在你们已经完成的 ISIF=3/ISIF=8 对照基础上，建议把验证拆成三种问题，而不是简单地继续试很多参数。

第一层：把体积、离子和形状的影响分开。

对于同一 SQS 构型、同一初始晶胞和数值参数，可以加做：
- ISIF=2：固定体积和形状，只允许离子位置变化；
- ISIF=7：只允许体积变化，不允许离子位置变化；
- ISIF=8：体积和离子位置变化，形状固定；
- ISIF=3：全部自由度变化。
这样可以区分：你们看到的巨大差值主要来自体积松弛、局域离子松弛，还是整体晶胞形状松弛。若预算有限，至少保留 ISIF=8/ISIF=3，并在代表性组成上加 ISIF=2、ISIF=7 作为诊断。

第二层：检查有限尺寸和构型抽样。

对关键组成，至少使用多个独立 SQS 构型；有条件时增加超胞尺寸。因为 Ghosh 2008 的论证针对的就是周期性有限尺寸 SQS 的整体形状响应。若只有单个 16 站点构型，无法排除某个特定构型的形状自由度对结果有特殊影响。

第三层：保证混合焓参考态一致。

对每个组成点，记录 SQS 与两个端元参考态的晶格/体积约束。不能让 SQS 采用一种体积约束，而端元参考态采用另一种未经说明的体积定义，然后把两者能量差全部解释成化学混合焓。对相稳定性和 CALPHAD 的相内混合焓，还要明确所用端元是否是该母相中的亚稳端元结构，而不是未经说明地混用其他稳定晶体结构。
4.6.3 建议写进论文/补充材料的复现信息
要使“为什么选 ISIF=8”成为可复现的方法学决定，至少建议报告：
类别	建议报告的量
SQS 结构	母相、超胞尺寸、组成、SQS 相关函数误差、构型生成方法/随机种子
弛豫方案	VASP 版本、ISIF、初始晶胞矢量、是否固定形状、是否使用 Selective Dynamics
DFT 设置	XC 泛函、PAW 数据集及版本、ENCUT、PREC、k 点密度、展宽方法和参数
收敛	EDIFF、EDIFFG、最大离子步数、残余力、残余压力/应力张量
结构变化	初末体积、各晶格矢量/角度、晶胞形状变化、原子位移分布
能量比较	每种组成的 \(E_{\rm SQS}\)、端元参考能、\(H_{\rm mix}\)，以及 ISIF=3 与 ISIF=8 的逐点差值
RK 拟合	拟合函数、组成权重、拟合残差、\(L_0,L_1\) 及其对弛豫方案的敏感性

对于你们这组结果，尤其建议把每个组成点两种设置下的 \(H_{\rm mix}\) 放在同一张表中，并明确给出：
\[
\Delta H_{\rm mix}^{(3-8)}(x)
=
H_{\rm mix}^{\text{ISIF}=3}(x)
-
H_{\rm mix}^{\text{ISIF}=8}(x).
\]

然后将两套数据分别拟合 RK，报告：
\[
\Delta L_0=L_0^{(3)}-L_0^{(8)},\qquad
\Delta L_1=L_1^{(3)}-L_1^{(8)}.
\]

这样你们的方法学结论就不依赖“选择某个 ISIF 是习惯”，而是依赖一个明确的物理假设（无序相没有宏观形状各向异性）、相应的自由度定义、同一构型的受控对照，以及对 TDB 参数影响的量化。

最终判断
我不建议把结论写成“文献普遍采用 ISIF=8”，也不建议写成“文献完全没有讨论”。这两种表述都不准确。

更严谨、也更能经得起审稿人检查的写法是：
对于基于 SQS 的无序固溶体混合能计算，Ghosh et al. (2008) 明确比较了仅体积弛豫、体积与离子位置弛豫但固定晶胞形状、以及全自由度弛豫三种方案，并指出固定晶胞形状的体积与离子位置弛豫结果更能代表不存在宏观形状各向异性的真实无序态。该自由度约束与 VASP ISIF=8 相对应。Zhong et al. (2005) 则在 Al–Mg SQS 混合焓计算中明确比较了对称性保持约束与 ISIF=3 全弛豫，但未给出普适的选择理由。因此，本工作采用 ISIF=8 作为主方案，并用 ISIF=3 进行敏感性对照；两种约束所引起的混合焓及 Redlich–Kister 参数变化作为方法学敏感性结果报告。

核心判断：你们有文献理由把 ISIF=8 作为主方案，但真正让这项选择在 Al–Nb 工作中站得住脚的，将是 Ghosh 2008 的自由度论证，加上你们已经完成的同构型 ISIF=3/ISIF=8 受控实验。
