# cis-eQTL MR 假阴性审查

## 结论

组织不匹配、单变异工具、最近基因注释和多重校正中的任何一项，都可能让真实信号未被识别。当前数据支持的结论是：

> 在指定候选基因、现有 bulk GTEx 组织和当前 MR/共定位精度下，没有识别出可稳定重复的基因级偏头痛特异信号。

当前结果不支持“这些基因与偏头痛无关”，也不支持“基因层面不存在相对特异靶点”。

## 扩展分析更新

- 已筛查 49 个 GTEx v8 成人组织；43 个组织含至少一个候选 eGene，共 147 个基因-组织组合。
- 31 个组合含至少两个独立 eQTL，其中 26 个完成多工具 MR。
- 5/26 个原发偏头痛 IVW 模型达到 P<0.05；2/9 个至少三工具模型同时达到 IVW 和加权中位数显著。
- 0/26 个模型同时满足 IVW、加权中位数、Egger 截距和 Cochran Q 四项稳健条件。
- 156 个原发对比较的特异性检验中，5 个通过 FDR。
- 17 个基因-组织组合完成完整基因座 `coloc.susie`。每个组合纳入 2,601–7,303 个共同 SNP，中位数 4,356 个。
- 17/17 个 eQTL 和 FinnGen SuSiE 模型均收敛；7 个组合在两套数据中均产生可信集，共 11 个可信集配对。
- 仅 REEP3–睾丸达到 PP.H4=0.880；其余配对组合的 PP.H4 均低于 0.50。

## 1. 组织覆盖

原始主分析只使用脑皮质和全血。偏头痛更直接相关的三叉神经节、脑膜血管和特定神经元亚群仍未覆盖。扩展分析增加了 43 个 GTEx 组织，但 bulk 组织中的表达信号仍可能被其他细胞类型稀释。

现有数据还显示：

- CACNA1A 的扩展筛查仅在全血中保留候选 eGene。
- IRAG1、PHACTR1 和 REEP3 在多个脑区及全血中均有 eGene。
- LRP1 在多种组织中有 eGene，但完整基因座结果不支持共享因果变异。

因此，组织覆盖仍是明确的潜在漏检来源。

## 2. 工具变量

主分析中 54 个基因级 MR 组合的 F 值为 16.24–172.97，均高于常用的 F>10 门槛。问题不是简单的“弱工具”，而是许多组合只有一个 cis-eQTL 变异：

- 无法检验水平多效性；
- 无法使用 MR-Egger 或加权中位数等多工具稳健性方法；
- 若单一变异只标记一个局部调控信号，会漏掉其他独立 eQTL；
- 原发偏头痛 MR 标准误为 0.08–0.25，区间仍较宽。

54 个基因级特异性差异的 95% 区间宽度为 0.42–1.39 log-odds 单位，中位数为 0.98。当前结果应解释为“估计不够精确且缺乏稳健性检验”，不能解释为明确的零效应。

## 3. 基因选择与共定位

原分析以 FinnGen 的 nearest-gene 注释作为入口。该注释只表示距离，不表示因果基因。

主筛选仍有明显缺口：

- 17 个 Tier 1/2 lead 中，只有 10 个进入蛋白编码候选基因表。
- 其余 7 个高优先级区域没有进入常见蛋白编码 cis-eQTL 筛选。
- nearest gene 的身份本身未经扰动实验验证。

完整基因座共定位已经补做，但结果更保守，而不是恢复旧信号：

- PHACTR1 在胫动脉有 1 个 eQTL 可信集，但 FinnGen 没有可信集。
- LRP1 在日晒皮肤有 1 个 eQTL 和 4 个 FinnGen 可信集；最高 PP.H4 仅为 0.031，而 PP.H3 为 0.953。
- CACNA1A、IRAG1 和 PINX1 均缺少可配对的双侧可信集。
- REEP3–睾丸是唯一 PP.H4≥0.80 的结果，但 eQTL 和 FinnGen 最高 PIP 仅为
  0.041 和 0.084，且组织治疗相关性不明确；只能解释为 hypothesis-generating，
  不能称为药物靶点。

因此，旧的可信集限制 `coloc.abf` 结果不再作为正文主要证据。

## 4. FDR 校正

54 次比较加 FDR 会减少假阳性，但主分析未通过并非主要由 FDR 造成：

- 未校正的最小 P 值为 0.109；
- 未校正时也没有任何 P<0.05；
- 54 个 95% 区间全部包含 0；
- 最小 FDR 为 0.93。

FDR 是次要解释；组织不匹配、基因映射不确定和单变异 MR 的区间过宽更主要。

## 5. 共享对照与 comparator 相关性

主分析采用零协方差假设。由于 FinnGen 表型可能共享对照，效应差的标准误会随
migraine 与 comparator 原始 log-odds 估计的相关方向而变化。我们在原始相关系数
0.00、0.25、0.50、0.75 和 0.95 下重新计算了全部 126 个效应差、FDR、关系分类
和 Tier。

| 原始相关假设 | migraine-predominant | similar | comparator-predominant | Tier 1/2 | 原 Tier 1/2 保留 |
|---:|---:|---:|---:|---:|---:|
| 0.00 | 110 | 11 | 0 | 17 | 17 |
| 0.25 | 112 | 9 | 0 | 18 | 17 |
| 0.50 | 112 | 9 | 0 | 18 | 17 |
| 0.75 | 115 | 6 | 0 | 19 | 17 |
| 0.95 | 117 | 4 | 0 | 19 | 17 |

结论是：原来的 17 个 Tier 1/2 区域在所有情景下均保留，候选集稳健；但严格
Tier 标签并非不敏感，0.95 压力情景下共有 6 个区域标签变化，并有两个探索性
区域进入扩展的 Tier 1/2 集合。该分析是压力测试，不是真实个体重叠估计。

## 6. 完整基因座共定位的边界

完整基因座分析保留 lead 两侧各 1 Mb 内所有通过等位一致、MAF≥0.01 和缺失率≤2% 质控的双等位 SNP，不做 top-SNP 截断或 LD 剪枝。EUR LD 来自 1000 Genomes 30x phased GRCh38 的 503 个样本。

该分析仍有关键边界：

- LD 是外部 1000 Genomes EUR，并非 FinnGen 芬兰人群或 in-sample LD；
- FinnGen 与 GTEx 的样本来源和祖先结构不同；
- 10/17 个组合没有形成双侧可信集，不能解释为“不存在因果效应”；
- SuSiE 的 L=10 是预设上限，复杂位点可能被简化；
- PP.H4 取可信集配对中的最大值，不代表整个基因座只有一个共享信号。

因此，最稳妥的表述是：完整 SNP 分析没有保留旧的可信集阳性，而不是“已排除这些基因”。

## 建议写入论文的准确表述

可以使用：

> The 54 gene-level specificity contrasts were imprecise and did not identify a significant migraine-predominant signal before or after FDR correction.

也可以使用：

> Full-locus SuSiE retained only a hypothesis-generating REEP3-testis signal at PP.H4>=0.80; earlier PHACTR1, LRP1, and PINX1 credible-set signals were not reproduced.

不建议使用：

> No gene showed migraine specificity.

> Full-locus colocalisation proved that these genes are not causal.
