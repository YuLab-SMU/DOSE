# DOSE 人—鼠跨物种疾病解释：总体研究与开发规划

> **文档地位：**本文件是人—鼠跨物种方向的战略总纲，用于统一科学问题、产品定位、证据语义、方法路线和评估门槛。它不是接口规格，也不承诺所有设想都会实现。  
> **范围：**人类疾病与小鼠模型，不扩展到泛物种；DOSE 提供知识解释与候选排序，不做临床诊断，也不替代实验设计。

## 1. 总目标：解释疾病与模型之间的对应，而非做一次跨物种富集

DOSE 的长期目标，是让研究者能用结构化、可追溯、可检验的证据回答：

1. **给定一个人类疾病：**哪些小鼠模型适合研究它的哪些方面？模型之间有什么差别、证据缺口和限制？
2. **给定一个小鼠模型及其观察结果：**它在多大程度上再现了人类疾病？哪些方面一致、哪些相反、哪些尚未测量？
3. **给定小鼠实验数据：**它为哪些人类疾病或疾病过程提供线索？哪些基因和表型路径支持这些线索？
4. **给定两个疾病或疾病—模型组合：**它们共享什么基因、表型和模型证据？相似来自疾病本体结构还是具体生物学特征？

因此，核心分析对象不是一个孤立的 `p-value`，而是一个**有方向、有粒度、有来源的疾病—模型证据关系**。目标是从“命中什么”进步到“模型代表疾病的什么、凭什么、没覆盖什么”。

## 2. 研究定位（2026-11-15 确定）

- 人—鼠基因同源映射后的 HDO ORA 是有用的、透明的**基线**。它建立最低比较标准，不承担方法创新的任务，不要求通过单一数据集调参获得漂亮排名。
- 研究差异化应来自**人类疾病表型与小鼠模型表型的结构化比较**，并与遗传/基因证据互补。
- 目标不是合并多种分数制造一个看似精确的总分，而是建立一个更可解释、更可评估的疾病—模型比较框架。
- 生物学上的“未观察到/未注释”不等于“不符合”；缺少数据要表达为**未知或不可评估**，不是负证据。
- 单个疾病、单个模型的成功案例不构成总体有效性。方法主张必须通过冻结数据、多模型/多疾病评估和对照实验支持。

### 2.1 非目标

- 不建小鼠模型数据库浏览器，也不重新发布 MGI/HPO/IMPC 的原始数据。
- 不做临床诊断、致病性判定或用药建议；输出停留在研究解释与假设生成。
- 不做跨物种表达量插补，不把人类表达谱“翻译”成小鼠表达谱。
- 不扩展到人—鼠以外的物种；其他模式生物留待另行决策。
- 不为追求单一数据集上的漂亮排名而调基线；不把调过的基线包装成创新。
- 不在缺少独立验证的情况下发布综合总分，也不让 LLM 参与打分或排序。

## 3. 概念模型：保留关系方向和证据状态

主证据链：

```text
人类疾病
 ├─ 疾病基因/遗传证据 ── 人类基因 ── 人鼠同源 ── 小鼠基因/等位基因
 └─ 人类疾病表型（HPO） ── 版本化 MP–HPO 关系 ── 小鼠模型表型（MP）
                                                    │
                                          基因型/模型/实验上下文
```

每条链都要保留：实体 ID、物种、关系/映射 predicate、证据方向、来源、版本、参考文献（若有）、映射覆盖与状态。

解释层区分下列状态，而不是压成一个真假标签。**这四个就是 `doseInterpretResult` 现有的 `direction` 取值**（见 [interpretDisease.R:32](<../R/interpretDisease.R#L32>)），文档不得另造第五个值：

- **支持（support）**：在实际评估/注释中出现相符证据。
- **冲突（conflict）**：有明确的反向或否定记录；例如可靠的 NOT 表型，而不是没有注释。
- **缺失（missing）**：数据未覆盖或未报告，不能判定。本文件中文写作“未知”，但写进结果时一律用 `missing`。
- **歧义（ambiguous）**：实体或跨本体映射不能唯一解释。

另有“**不可计算**”这一概念，但它**不是** evidence direction，而是结果级状态：当映射覆盖或分母不足以构成有效比较时，在 `parameters$analysis_status` 中标记（沿用鼠路径 `no_mapping` / `no_annotation` 的既有模式），且该比较不进入排序分母。若日后确需把它升格为 evidence 状态，必须另立 ADR 修改契约。

疾病可以由多个层级的表型构成，模型也受等位基因、合子型、背景品系、年龄、性别、组织、诱导条件等影响。因此需同时考虑：

- **模型实体**：优先用稳定 genotype/allele 标识；
- **实验上下文**：品系、性别、年龄、合子型、处理、组织等作为 profile/证据限定；
- **疾病表型 profile**：带 qualifier、频率、起病、NOT、证据码等原始语义；
- **模型观察 profile**：具体上下文下记录的 MP 证据。

“一个基因模型”不能自动等于“一个疾病模型”；“模型呈现若干相似表型”也不能自动等于“模型总体上复现了疾病”。

## 4. 方法主线：基线、表型核心、联合解释三层

### 4.1 Baseline：只做基因映射与 HDO 富集

已实现的鼠 Entrez 向量 → 全表严格一对一映射 → 显式实验背景投影 → HDO ORA，应作为**必备基线**保留。

基线的作用：

- 定义没有表型方法时的最低比较水平；
- 检验同源映射及分析背景的统计口径；
- 让新方法可通过配对比较证明增量；
- 为纯基因数据用户提供一个轻量入口。

基线的限制也必须清楚：它只看到基因集合及 HDO 基因注释，不知道模型的实际临床样表型；富集关联不是疾病诊断、病因证据或模型适用性结论。不要为它虚构“模型复现度”。

### 4.2 主研究方向：以语义相似性驱动表型比较

DOSE 现有的 ontology semantic similarity 能力应当成为跨物种主线的方法基础，而不是旁支。目标不是把 HPO 与 MP 术语做字符串匹配或只计算精确 ID 交集，而是：

1. 在 HPO 内利用本体结构、信息量和语义相似性组织人类疾病 profile；
2. 在 MP 内利用相同原则组织小鼠模型 profile；
3. 通过有来源、有 predicate、有版本的 MP–HPO cross-ontology mapping 建立跨本体锚点；
4. 在这些可审计锚点和映射关系约束下，计算疾病 profile 与模型 profile 的语义相似和覆盖；
5. 将相似分解回可检查的 HPO–MP 匹配对、映射路径、信息量和原始注释来源。

**分工要清晰：**MP–HPO mapping 说明“两个本体中的哪些术语可以跨本体关联、关系是什么”；语义相似性说明“一个 profile 与另一个 profile 在术语层级与信息内容上有多接近”。语义相似不能替代跨本体映射，跨本体映射也不能自动证明术语等价。两者都要接受 coverage、predicate 和误匹配审计。DOSE 可复用其 HPO/MPO 本体语义结构和 IC/term-similarity 基础；跨本体部分需单独验证，不能假定当前 HPO 与 MPO 的单体语义分数可直接横向比较。

优先研究两个互补任务：

**A. 给定人类疾病，选择研究模型**

- 把疾病的 HPO profile 与各 genotype/allele model 在特定上下文下的 MP profile 比较；
- 报告匹配、疾病表型覆盖、模型额外表型、冲突、未知和可计算覆盖率；
- 模型级排序只作为用户筛选工具，分项证据应可见；
- 已知 MGI 疾病—模型标注用于 lookup/参照，不得混入 discovery 分数或训练/测试特征。

**B. 给定小鼠模型/观察，估计其人类疾病相关性**

- 用模型 MP profile 对比人类疾病 HPO profiles；
- 返回最相符疾病与成对匹配表型，逐项说明支持、冲突、未知及映射覆盖；
- 再可选叠加基因/ortholog/HDO disease-gene 基线证据；
- 严格区分“模型表型支持疾病相似”与“基因表达富集指向疾病”。

### 4.3 联合层：互补证据，不默认黑箱总分

先比较各证据通道：

1. 基因/ortholog + HDO baseline；
2. phenotype only；
3. gene + phenotype 的联合模型。

第一版联合输出应优先保留**多维 profile**，例如 gene evidence、phenotype similarity、disease-feature coverage、explicit conflict、可计算比例，而不急于加权求和。只有在多数据集、多疾病的训练/验证方案冻结且权重能在独立数据上稳定校准后，才评估综合分数是否有实用价值。若各通道意见不一致，应展示不一致而非强行平均。

## 5. 表型方法的关键科学选择

### 5.1 MP–HPO 映射不是名字转换

- 选择有版本、有来源、可追溯 predicate 的 SSSOM/同等映射资源；
- exact、broad、narrow、related、ambiguous 等关系必须分开；不能一律视为等价；
- 默认评分只使用**经 coverage 审计后书面预先登记**的 curated predicates；词面/祖先扩展只能作为标记清楚的敏感性分析；
- 评估映射覆盖：按疾病、模型、predicate、信息量和数据来源分层；低覆盖时 abstain/报告不可计算，不给零分。

### 5.2 phenotype profile 的方向性与信息量

建议至少分开报告：

- **疾病表型覆盖**：疾病关心的 HPO 表现中，有多少能在模型 MP 证据中找到支持；
- **模型表型对应度**：模型观察的 MP 表型中，有多少与该疾病 profile 相关；在 §5.3 选定比较方向与 predicate 后，用 HPO–MP 语义相似性计算，并将 term-pair 支持暴露给用户；
- **明确冲突**：只有带可靠 negation/反向 qualifier 的证据可算冲突；
- **额外模型表型**：相关但超出疾病 profile 的表现，单独报告，不一概作为反证；
- **可计算 coverage**：有有效跨本体映射和足够 profile 信息的部分。

考虑疾病 HPO 的 frequency、onset、sex、qualifier 和信息量；考虑模型 MP 的 evidence code、参考文献、遗传背景和上下文。防止“表型多的模型天然分高”：用覆盖率/去冗余和可用性分母，而非原始条数。

### 5.3 Stage 2 内确定、锁定测试前冻结的方法项

当前缺乏足够的 MP–HPO coverage 与误差审计，故以下是**候选设计空间**，不是已经选择的正式评分方法。Stage 1 先测数据覆盖、歧义、扩张率和 profile 组成；Stage 2 再在开发/验证数据上比较少量预注册候选。看过最终测试结果后不得改算法、阈值或权重；如改，须视为新方法并重新建立锁定测试。

1. **跨本体比较方向（候选）**：方向甲是疾病 HPO profile 投影至 MP 空间后作 MP 本体内比较；方向乙是映射锚定的 HPO–MP term-pair 比较。（方向用“甲/乙”，避免与 §7.2 的评估对照 baseline A/B 混淆。）两者都不能仅凭“共用同一 IC 尺度”就认为消除了映射偏差；需报告一对多扩张、歧义、被排除比例和有效 profile 分母。反向投影可作敏感性分析。
2. **映射 predicate（待 coverage audit）**：exact、broad、narrow、related 等分层统计覆盖和误差；主分析接受哪些 predicate 尚不冻结。不得先假设 broad 映射既可用又可靠。词面匹配/祖先扩展仅作独立标记的敏感性分析。
3. **相似度度量（候选）**：Resnik、Wang 等作为候选，不预选胜者；在开发/验证集比较后固定一个主度量，其余只作预注册敏感性分析。
4. **profile 聚合（候选）**：比较非对称 best-match average 与其他少量预注册方案。明确每个原始 HPO 证据最多贡献一次；若一个 HPO 映射到多个 MP，不按映射行数重复计权。分别定义：原始疾病表型数、成功映射的唯一 HPO 数、有效 MP 锚点数、匹配 pair 数及 coverage 分母。
5. **HPOA frequency/qualifier**：NOT 注释排除。frequency 的主处理方式须根据原始字段覆盖与语义审计后，在锁定评估前冻结；高频阈值/分档只作为预注册敏感性分析，不能按排名挑阈值。
6. **多上下文模型**：同一 genotype 的品系/年龄/性别/组织等 profile 默认分开比较。best-context 只作报告摘要，不充当模型主分；并集 profile 只作敏感性分析并标记可能抬高覆盖率。
7. **不可计算规则**：有效映射唯一 term 数的最低门槛尚待 coverage audit 决定。门槛冻结后，低于门槛的比较在 `parameters$analysis_status` 标记为不可计算并 abstain（不是 evidence `direction` 值）；不赋 0 分、不把不可计算项放入排序分母。

## 6. 证据治理和防泄漏是方法的一部分

1. **疾病 ID 统一**：DOID、OMIM、ORPHA、MONDO 等只能经版本化映射连接；保留 predicate 和 source ID。名称相同不等价，非 exact mapping 不进入默认标签或 join。
2. **血缘追踪**：每条 score feature 必须可逆向追到来源行、参考文献和转换路径。删除被评估的疾病—模型标签时，所有来源相同/由其派生的基因和表型特征都必须一起移除。
3. **一条证据只贡献其定义的一次**：多基因、多 allele、多参考文献、多 MP 不能因为 join 膨胀而重复增加模型分数。
4. **缺失不作阴性**：未测量、未注释、没映射与明确 NOT 分开编码。
5. **版本冻结**：每个发布数据层包括源版本、访问时间、license、schema、checksums、primary/foreign keys、join cardinality、构建脚本 commit；测试不得依赖 mutable latest 或网络。
6. **分清查库与发现**：已知模型注释是 lookup evidence/评估标签，不能作为预测的输入特征。lookup coverage 与 discovery ranking 分开报告。

## 7. 评估策略：评估相对基线的增量，不只看单一命中

### 7.1 主要 benchmark

- **疾病 → 小鼠模型**：在固定候选模型集合中，是否把未参与特征构建的真实关联模型排前？优先 temporal release split；否则按 disease 分组且清除整个标签的派生证据链。未标注模型是 unknown，不是负例。
- **小鼠模型/观察 → 人类疾病**：留出模型与疾病/来源后，是否找回关联疾病？对同疾病的近亲模型应进行 group split，避免相似模型泄漏。
- **表型增益**：在完全相同的 test folds、候选宇宙、基因证据、调参分区上做 paired baseline vs phenotype-only vs joint comparison。
- **标签循环性检查**：MGI 等来源的 disease–model 关联本身有一部分是依据表型相似性策展的，用它当表型方法的真值可能构成循环。必须报告：(a) 按 curation 证据类型分层的结果（遗传证据 vs 表型推断）；(b) 仅用遗传证据策展子集复核主结论；(c) 若证据类型/策展依据无法可靠获得，则将此项标为未解决风险，不能用该 benchmark 单独证明表型方法有效；(d) 若分层后增益消失，按“标签与方法是同一推理”如实降级主张。

### 7.2 Baselines 与消融

必须至少比较：

- direct MGI lookup（只作已有知识覆盖，不称 discovery baseline）；
- gene/ortholog/HDO ORA（已实现基线）；
- **baseline A — 同映射集、无语义扩展**：使用与主方法**完全相同**的 MP–HPO 映射集合与 predicate，但只做映射后的严格等值配对，不做语义相似扩展。只有相对 A 的增量才可以归因于“语义相似性”本身；
- **baseline B — 仅 exact 映射 + 无语义**：映射集合也收缩为严格 exact predicate。它用于单独测量“映射范围变宽”带来的贡献，结果必须与 A 分列报告，不能用来替代 A；
- phenotype-only（语义相似）；
- joint gene + phenotype；
- 适当的随机/打乱 phenotype 和 coverage-matched null。

若语义 phenotype 方法不能稳定优于 baseline A，则只能主张“映射范围扩大或语义扩展提高了解释覆盖”，不能主张语义相似性改善了排序。若相对 A 为负、相对 B 为正，说明增益主要来自更宽的映射，必须如实这样写。

若 proposed phenotype/joint 方法没有稳定优于 gene-only baseline，应如实报告：它可能增加解释性或 coverage insight，但暂未证明排名增益。

### 7.3 Metrics 和报告维度

- 排序：主指标只选一个、预先登记；如正例排序任务用 MRR，明确未标注模型当作 unlabeled 时，MRR 衡量的是已标注正例的检索而非真实性能上限；Recall@k、NDCG 作为次指标；
- 仅对有可信负例的子集报告 AUROC/AUPRC；未知标签不编码为负；
- 所有方法用配对 folds/候选集比较，按疾病 cluster bootstrap 给 CI；报告每疾病结果和分布，不只 pooled mean；
- 同时报 coverage、abstention、可计算率、mapping ambiguity、annotation density；
- stratify by gene-set size, phenotype-set size, disease prevalence, model/profile coverage, ortholog coverage, mapping predicate/IC；
- 检查 degree/annotation-volume bias，防止模型/疾病因资料多而获益。

### 7.4 Case study 的地位

DMD/mdx 是调试和讲清 pipeline 的案例，不是总体 benchmark。至少需要多个疾病家族、多个模型/allele/context，以及预先固定的低覆盖/歧义案例。真实数据例子不能用于临时挑选 predicate、权重、阈值后再当独立验证。

## 8. 阶段路线图与停止/继续门槛

### Stage 0 — Freeze scope and baseline (已大体完成)

- 保持当前 mouse-gene → human-HDO ORA 作为 baseline；严格全表映射、显式背景、结果审计与输入指纹保留。
- 冻结当前基线版本、同源表快照和 HDO 快照；公开说明其统计含义及局限。
- 真实 DMD 案例仅作 sanity check；不继续优化原始 ORA 排名。

**Exit:** baseline 可重复、用户能看到损失与证据；对 baseline “准确率”不过度宣称。

### Stage 1 — Phenotype data and mapping audit (下一个核心工作)

- MGI model/genotype、MP profile、HPOA disease profile、MP–HPO mapping 与 disease-ID crosswalk 的 schema/source/license/版本审计。
- 定义 model/profile/context 实体规则、negative/qualifier 规则、映射 predicate vocabulary。
- 分离三种数据角色并写入 manifest：开发样例（可反复查看）、验证集（可调方案但记录所有选择）、锁定测试集（算法/predicate/阈值/聚合规则冻结前不得查看结果）。若样本量不足以分出这些集合，明确降级为探索性 case study，不宣称独立泛化评估。
- 冻结测试标签、候选宇宙、数据来源与证据血缘；报告 coverage + mapping ambiguity + profile completeness，不先设计总分。

**Gate:** 来源及许可清楚；join 关系可审计；锁定测试集边界及访问规则清楚；HPO/MP 映射 coverage 的**判定阈值必须在看到 coverage 数字之前以书面形式登记**，再据此判定是否达到可接受标准，或明确限定支持范围。阈值事后调整必须作为新的预注册并说明原因。未过时只做 lookup/证据导览，不做 phenotype ranking。

### Stage 2 — Descriptive semantic phenotype comparison (先解释，后排序)

- 构造 disease HPO profile 与 model-context MP profile；实现 matched（support）/ conflict / missing / extra phenotype 的可检查对照。
- 复用并核验 DOSE 的 HPO/MPO 本体内 semantic similarity / IC 计算；再用版本化 MP–HPO mapping 作为跨本体锚点，开发 profile-to-profile semantic comparison。
- 用简单、冻结的语义/信息量方法做 profile comparison 与 coverage 分项，报告有效分母；把每个聚合相似度分解为可审计 term pairs、predicate、IC 和证据来源。
- 和手工/已知案例、打乱 mapping/null、人工可复核样例对照。

**Gate:** profile 匹配方向合理；否定/缺失语义正确；结果不由 annotation count 单独驱动；低覆盖 query 能正确 abstain。

### Stage 3 — Phenotype-aware ranking and paired baseline comparison

- 在冻结 benchmark 上做配对比较，至少并列四个对照：gene/ortholog ORA 基线、baseline A（同映射集、无语义扩展）、baseline B（仅 exact 映射、无语义）、以及 phenotype-only 与 phenotype+gene 两种主方法变体。少跑任何一个都不构成完整比较。
- 参数/权重在训练或验证疾病上确定，test 疾病/模型完全隔离；先不用 LLM。
- 对不同任务分别校准，lookup 标签绝不作为特征。

**Gate（预注册，必须在查看锁定测试结果前定稿）：**

- Stage 1 先按可用标签数、疾病内相关性和疾病级 bootstrap 的最小可检测效应估算评估规模。暂定“8 个疾病、2 个疾病家族”只够启动探索，不自动证明一般化；最终最低规模由预注册的功效/精度分析确定；
- 主指标只选一个。若 benchmark 仅有已知正例、未标注模型仍是 PU（positive-unlabeled），暂定 MRR；此时 MRR 只解释为“已知正例的检索表现”，不能解释为区分能力。若问题要求判断适用/不适用，必须另建有可信负例或 independently adjudicated relevance grades 的 benchmark；在此之前不得声称模型判别能力。
- 在冻结 benchmark 上，相对 gene baseline **且** 相对 baseline A（同映射集、无语义扩展）的预注册主指标配对差，其按疾病 cluster bootstrap 95% CI 下界 > 0；相对 baseline B 的结果单独报告，不作为通过条件，但必须公开；
- 增益在按注释密度、表型数、ortholog 覆盖率分层后仍成立；
- 分层检验（遗传证据 vs 表型推断）后结论不翻转。

未达到上述任一条，则停止“改进排序”的主张，转而定位解释性价值与适用范围，并在文档中明确记录为负结果。

### Stage 4 — Unified interpretation integration

- 将已通过验证的 phenotype evidence 接入单一 `interpretDisease()` / `doseInterpretResult` contract。
- 支持 human disease → models 与 mouse model/phenotype → human disease 两种有明确方向的分析。
- 接入 gene-set adapters 时只收 plain vectors/lists；不依赖 Seurat/空间包。
- 可视化负责呈现匹配/冲突/覆盖与 score components，不制造新的 score semantics。

### Stage 5 — Optional explanation and data expansion

- Template 优先；LLM 仅对结构化证据做摘要，不生成/修改分数、证据和排序。
- GenCC/Open Targets/IMPC 仅在核心表型链路证明有用且许可/版本治理通过后扩展。
- 单细胞/空间整合保持薄 adapter，不改变 DOSE 的职责边界。

### 8.1 排期与交付边界

不设未经评估的日期承诺，只固定顺序与“下一版能交付什么”：

- **下一版（4.7.x 线）**：只做 Stage 1 的审计产物——数据 schema、来源与许可清单、映射 predicate 词表、coverage 与歧义报告、冻结的评测语料清单。**不**新增表型评分 API，**不**改 `interpretDisease()` 的 phenotype 路径。
- **其后一版**：Stage 2 的只读比较结果（term-pair 对照 + coverage 分项），仍不对外承诺排序能力。
- **再后**：Stage 3 的配对评估报告；通过 gate 才进入 Stage 4 接口集成。
- 每一版都必须保留 gene baseline 的既有行为与测试；表型工作不得悄悄改变基线输出。

## 9. 现有文档与设计决策如何归位

- 本文件是**战略总纲**，明确 scientific story、baseline vs innovation、ontology semantic similarity 主线、评价和 stage gates。
- [cross-species roadmap](<cross-species-disease-interpretation-roadmap.md>) 保留详细数据产品、API/数据 schema 和未来实现细节；与本战略冲突时，更新其阶段优先级以匹配本文件，且不把路线图愿景写成已实现能力。
- [DeepRare-inspired plan](<deeprare-inspired-dose-development-plan.md>) 作为证据对象、解释层和软件执行规范；LLM 不是核心科学贡献。
- [ADR 0001](<adr/0001-canonical-interpretation-contract.md>) 与 [ADR 0002](<adr/0002-gate-reserved-interpretation-paths.md>) 继续约束公共接口和 gated paths；其中 `target = "both"` 部分已由 [ADR 0003](<adr/0003-enable-both-target.md>) 取代。
- [ADR 0004](<adr/0004-baseline-vs-phenotype-strategy.md>) 记录本文件的核心决策：基线定位、表型语义主线、以及“必须与基线配对比较”的评估纪律。
- **编号约定**：Stage 0–5 只在本文件定义；roadmap 中的 "Phase" 是 workstream，不得当作第二套路线图或第二套 gate。
- [mouse ORA usage](<mouse-human-ora.md>) 描述已实现 baseline；[real-data check](<mouse-human-ora-real-data.md>) 与 [ranking exploration](<mouse-human-ora-ranking-exploration.md>) 是局部方法记录，不等同整体路线图，也不证明表型增益。

## 10. 论文级核心主张（待数据门槛通过后使用）

> DOSE 是一个人—鼠疾病解释框架：把人类疾病表型与小鼠遗传模型表型进行显式、版本化、可追溯的跨本体比较，并与基因/同源证据并列整合，从而解释候选模型覆盖疾病的哪些方面、证据在哪里一致或冲突、哪些结论因数据不足而未知。其价值以相对简单基因映射 ORA 基线的可重复增量和更高的解释性衡量，而不是以一个不可分解的总分衡量。

这是研究目标，不是当前 package 已验证的性能结论。若 mapping coverage、provenance、held-out evaluation 或重复验证未通过，应收窄主张并公开负结果。
