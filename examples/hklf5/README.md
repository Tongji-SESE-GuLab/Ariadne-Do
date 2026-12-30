# Ni 配合物双晶联合精修

Sarah E. Ruiz, Hadi D. Arman and Rafael A. Adrian. *Bis[2,6-bis(benzimidazol-2-yl)pyridine-κ³N,N′,N′′]nickel(II) bis(trifluoromethanesulfonate) diethyl ether monosolvate*. IUCrData **9** (2024), x240088. [DOI](https://doi.org/10.1107/S2414314624000889) · [PMC10842276](https://pmc.ncbi.nlm.nih.gov/articles/PMC10842276/) · [原始 CIF](https://pmc-oa-opendata.s3.amazonaws.com/PMC10842276.1/x-09-x240088-sup1.cif)

© Ruiz et al. 2024，按 [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) 提供。`overlap.hkl` 是原始数据块 I 中提取的六列 HKLF 5 观测，沿用 Ariadne Pro Twins 2.3 公开样例，去掉文件尾和精修文本。`model.cif` 是据此准备的 AriadneXL 起始模型。复核原始发表结果请同时查阅上面的原始 CIF。

共 11,492 个总强度，14,574 行晶畴贡献，其中 3,082 组有多个贡献，保留 71 个负观测。每个重叠组在目标函数中占一项。基准计算以 0.58962 和 0.41038 为晶畴分数起点，并联合精修。采用两个不同起点、重新估计权重或划分独立反射族时，拟合量与计时应分别记录。

| 配方 | 用途 |
|---|---|
| `workflow.json` | 同相假设下进行多起点精修并检索重叠组和协方差 |
| `article.json` | 使用申报权重及迭代重加权的精修流程 |
| `weights.json` | 用相同分组比较观测标准差与经验权重 |

复制目录后运行，例如 `ariadne-do workflow workflow.json --root . --allow-write --pretty`。计时数据的直接精修命令见 [主说明](../../README.md)。
