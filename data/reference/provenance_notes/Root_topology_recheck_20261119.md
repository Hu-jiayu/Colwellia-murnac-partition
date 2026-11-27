# 2026-11-19 根位置可行性报告的独立拓扑核查更正

本核查针对 Step1_root_feasibility_20261119.md 中原始114-tip PhyloPhlAn树的判读。原报告关于“61/52分裂不存在”“Colwellia非单系”“因此现树按配置人为定根”的结论不成立。原报告保留，不覆盖历史内容；涉及这些结论的部分应以本核查为准。

## 实际检查

使用当前提交稿Table S1a的113株accession→genus对应关系，检查原始Newick的无根边分裂，消除外群后比较无根拓扑，并直接沿外群连接点遍历相邻分支。额外用独立的token-stack边枚举复核61株非Colwellia分支。

1. 原始07_colwelliafaa.tre-b1000.treefile包含114 tips，113个内群accession与S1a完全匹配，唯一额外tip为GCF_003367475。
2. 文件最外层分支大小确为1/105/8，但这是无根Newick的序列化起点，不能据此判断生物学根，也不能把外群在105-tip部分内的位置解释为拓扑上的内群嵌入。
3. 外群直接连接节点的另外两条方向分别通向52株Colwellia，以及34株Cognaticolwellia＋16株Colwellia_A＋11株Pseudocolwellia。沿外群分支定根即可恢复61/52的内群基部分裂。
4. 原始树存在对应内群分支标签100。这是原树的分支支持标签，不是外群选择正确性或祖先配置的100%支持。
5. 限制到共同113 tips，原始114-tip树与现分析树各含110条不同的非平凡无根分裂，分裂对称差（未归一化RF）为0。因此它们的内群无根拓扑完全相同；此比较不声称分支长度相同。
6. 归档figtree_increase版本已在GCF_003367475处分出113/1，内群子节点为61/52。其内群拓扑同样与分析树一致。文件名中的increase不构成分支长度未改动的保证，本次未据此验证长度。

## 对现稿的影响

- 不能依据上述误判删除basal split，也不能补写“按配置分界人为定根”作为实际方法。
- 当前单外群参考拓扑与现分析树的61/52定根相容；这不等于15外群及多标记集稳健性已经验证。
- basal split如保留，应始终限于该参考拓扑；不得据此推断祖先MurNAc配置或一次获得/丢失历史。
- Methods可以进一步明确参考树采用GCF_003367475作为外群，并在移除外群后保留内群根；执行流程若要精确追溯，仍需原始定根命令/脚本。本核查不凭拓扑反推历史命令或操作动机。
- 96-tip/56-marker树及其日志、15外群筛选文件未在本次可读取桌面检索中找到，故没有独立复核其结果，不能确认它是本轮新重建还是既有树的复查。
- 即便96-tip扩展树存在冲突，也应先核对标记同源性、缺失、样本和模型；这与原114-tip树“没有61/52边”是不同命题。
- 本次不修改v27 Word，不把探索性HP分析直接加入投稿稿，也不据此宣称MBE路线已成功或必须终止。

## 核查输入及SHA256

- `/Users/hujiayu/Desktop/cursor/12_case_Colwellia/Colwellia_8/envclass_update_66_47/species_tree_113_labeled.nwk`
  SHA256: `5adb292f7221cc598fa0bea8b83bb540a3eb011e6cb8988e5956d3c86f0122c7`
- `/Users/hujiayu/Desktop/cursor/12_case_Colwellia/系统发育调和important_results_full_20261010/06_methods_and_QC/species_tree_113_labeled.nwk`
  SHA256: `5adb292f7221cc598fa0bea8b83bb540a3eb011e6cb8988e5956d3c86f0122c7`
- `/Users/hujiayu/Desktop/cursor/12_case_Colwellia/Colwellia_8/trees/07_colwelliafaa.tre-b1000.treefile`
  SHA256: `8d4403d5a80f5a4bd0414ec87c4dc99692e11df638c983073bff7d348ce030fa`
- `/Users/hujiayu/Desktop/cursor/12_case_Colwellia/Colwellia_8/trees/07_colwelliafaa.tre-b1000.figtree_increase.treefile`
  SHA256: `bd34cd1ddb83d7dfeab65870a798e8cdfe820edcc89f2d85e180b4bcd6c986b1`
- `/Users/hujiayu/Desktop/Deepwork/Colwellia/Fig2_reproducibility/input/07_colwelliafaa.tre-b1000.figtree_increase.treefile`
  SHA256: `bd34cd1ddb83d7dfeab65870a798e8cdfe820edcc89f2d85e180b4bcd6c986b1`

本次为既有树的确定性拓扑核对，未重新运行IQ-TREE、PastML、LSD2或AleRax。
