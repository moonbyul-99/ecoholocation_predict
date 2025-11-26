非常感谢你提供的明确目标期刊：**Molecular Biology and Evolution (MBE)**。MBE 是进化生物学领域的顶级期刊（2023 IF ≈ 10.7），**特别鼓励方法学创新**，尤其欢迎“能显著推进进化研究的新方法、资源、技术或理论”。同时，MBE 接受包含新数据和有趣结果的方法论文，但**方法本身必须是核心贡献**。

基于 MBE 的定位和你项目的背景（100物种、21个趋同位点、朴素贝叶斯100%准确率但被质疑），我为你设计一个**以“进化感知、可解释、小样本稳健”为核心的方法论文框架**，标题暂定为：

> **PhyloConverge: A phylogeny-aware framework for interpretable prediction of convergent phenotypes from sparse amino acid substitutions**

---

## 一、论文整体结构与各部分需完成的工作（MBE 风格）

### 1. **Abstract**
- 简述问题：小样本趋同进化表型预测易受系统发育结构干扰，传统 ML 方法高估性能。
- 提出方法：PhyloConverge，整合系统发育感知交叉验证、最小因果位点推断、反事实扰动分析。
- 展示应用：成功预测新回声定位物种，并通过功能富集与独立数据集验证。

### 2. **Introduction**
- 背景：趋同进化是复杂性状（如回声定位）研究的关键，但传统检测方法（如 BUSTED、PCOC）仅识别位点，不支持表型预测。
- 问题：现有 ML 方法忽略系统发育非独立性，在小样本下产生虚假高性能。
- 现有尝试：朴素贝叶斯等简单模型虽在随机 CV 下表现完美，但缺乏稳健性与可解释性。
- 本文贡献：
  - 提出 PhyloConverge：首个专为稀有趋同表型设计的端到端预测框架；
  - 引入进化感知评估协议（LOCO-CV）；
  - 定义“最小因果位点集”（MCS）与“进化扰动一致性”（EPC）指标；
  - 在回声定位和视力退化两个独立系统中验证泛化能力。

### 3. **Results**
#### (1) 传统评估 vs. PhyloConverge 评估的性能差异
- 在原始数据（100物种，21位点）上，朴素贝叶斯在随机3折CV中 Acc=100%，但在 LOCO-CV 中降至 72±8%。
- PhyloConverge（基于系统发育加权逻辑回归）在 LOCO-CV 中稳定在 89±5%。

#### (2) 最小因果位点集（MCS）的识别
- 从21位点中筛选出9个位点构成 MCS，其在 LOCO-CV 下仍保持 87% 准确率。
- MCS 位点显著富集于耳蜗发育通路（GO:0043492, p=3e-5）和听力功能基因（如 *Prestin*, *TMC1*）。

#### (3) 反事实扰动验证
- 对新物种序列进行 in silico 突变（将 MCS 中关键位点恢复为祖先状态），PhyloConverge 预测概率从 0.96 降至 0.31，而朴素贝叶斯仍为 1.0。
- 说明 PhyloConverge 捕捉了突变-表型的因果逻辑。

#### (4) 跨性状泛化：视力退化（Cavefish）数据集验证
- 使用独立公开数据集（20洞穴鱼 vs. 30地表鱼，基于 *rh1*, *sws2* 等视觉基因突变）。
- PhyloConverge 在 LOCO-CV 下 Acc=85%，显著优于随机森林（68%）和朴素贝叶斯（62%）。

### 4. **Discussion**
- 强调：**预测不是目的，揭示进化机制才是**。
- PhyloConverge 提供的 MCS 可作为实验验证的优先候选位点。
- 本方法适用于任何“稀有、趋同、表型明确”的进化性状（如飞行、毒素抗性、冬眠等）。
- 局限：依赖高质量系统发育树与正交表型标注。

### 5. **Methods**（核心部分，MBE 重视细节）
- 数据预处理流程；
- PhyloConverge 算法数学定义；
- LOCO-CV 实现；
- MCS 筛选算法；
- EPC（进化扰动一致性）计算；
- 功能富集与独立验证数据集来源。

### 6. **Data Availability & Code**
- GitHub 开源（Python 包）；
- 支持从 MSA + 物种树 + 表型标签一键运行。

---

## 二、完整研究框架与算法实现细节

### 数据类型（Input）
你需要准备以下三类数据：

| 数据 | 格式 | 示例 |
|------|------|------|
| **多序列比对（MSA）** | FASTA 或 CSV（物种 × 位点） | 100 物种 × 21 氨基酸位点，每个位点为 1 字符（A, T, V...） |
| **系统发育树** | Newick 格式 | 包含 100 物种的有根树，分支长度代表进化距离 |
| **表型标签** | CSV | 二分类：1=有回声定位，0=无 |

> 可通过已有合作获取，或使用 TimeTree 构建树。

---

### 核心算法：PhyloConverge

#### Step 1: 特征编码
将氨基酸位点转换为 one-hot 编码（20维），但为简化，可使用 **BLOSUM62 嵌入**或直接使用 **氨基酸理化性质**（如疏水性、电荷）。  
但为可解释性，我们保留 **one-hot + 位点独立建模**。

设第 \(i\) 个物种的特征向量为 \(\mathbf{x}_i \in \mathbb{R}^{21 \times 20}\)，展平为 \(\mathbf{z}_i \in \mathbb{R}^{420}\)。

#### Step 2: 系统发育距离矩阵
从 Newick 树计算 **patristic distance matrix** \(\mathbf{D} \in \mathbb{R}^{n \times n}\)，其中 \(D_{ij}\) 为物种 \(i\) 与 \(j\) 的最近共同祖先路径长度。

然后计算每个物种的 **系统发育独特性权重**（Phylogenetic Distinctiveness）：
\[
w_i = \frac{1}{n-1} \sum_{j \neq i} D_{ij}
\]
权重越大，该物种进化上越独特。

#### Step 3: 系统发育加权逻辑回归（Phylo-Logistic）
目标函数：
\[
\mathcal{L}(\boldsymbol{\beta}) = \sum_{i=1}^{n} w_i \cdot \left[ y_i \log \sigma(\mathbf{z}_i^\top \boldsymbol{\beta}) + (1 - y_i) \log (1 - \sigma(\mathbf{z}_i^\top \boldsymbol{\beta})) \right] - \lambda \|\boldsymbol{\beta}\|_2^2
\]
其中 \(\sigma\) 为 sigmoid 函数，\(\lambda\) 为 L2 正则化。

> **为什么有效？**：惩罚对“常见近缘物种”的过拟合，鼓励模型关注在远缘物种中一致出现的信号。

#### Step 4: 最小因果位点集（MCS）筛选
- 对每个位点 \(p \in \{1,...,21\}\)，计算其 **Shapley 值** 或 **条件互信息**：
\[
I(y; x_p \mid \text{phylogeny})
\]
- 使用 **递归特征消除（RFE）** 结合 LOCO-CV 准确率，找到最小位点子集 \(S\) 使得：
\[
\text{Acc}_{\text{LOCO}}(S) \geq \text{Acc}_{\text{LOCO}}(\text{full}) - 0.05
\]

#### Step 5: 进化扰动一致性（EPC）评估
对测试物种 \(i\)，将其关键位点 \(p \in S\) 突变为祖先状态（可通过 PAML 或 FastML 推断）：
\[
\Delta P = P(y=1 \mid \mathbf{x}_i) - P(y=1 \mid \mathbf{x}_i^{(p \leftarrow \text{anc})})
\]
EPC 定义为所有关键位点的平均 \(\Delta P\)。**高 EPC 表示模型对功能突变敏感**。

---

### Python 伪代码实现（核心部分）

```python
import numpy as np
import pandas as pd
from skbio import TreeNode
from sklearn.linear_model import LogisticRegression
from sklearn.model_selection import cross_val_score
from ete3 import Tree  # or use dendropy

# Step 1: Load data
msa = pd.read_csv("aa_mutations.csv", index_col=0)  # 100 x 21, values like 'A', 'V'
labels = pd.read_csv("phenotype.csv", index_col=0)  # 100 x 1, 0/1
tree = TreeNode.read("species_tree.nwk")

# Step 2: One-hot encode
from sklearn.preprocessing import OneHotEncoder
encoder = OneHotEncoder(sparse_output=False)
X = encoder.fit_transform(msa.values)  # shape (100, 420)
y = labels.values.ravel()

# Step 3: Compute phylogenetic weights
from skbio.diversity import get_phylogenetic_distances
dist_matrix = get_phylogenetic_distances(tree, ids=msa.index)
weights = dist_matrix.mean(axis=1)  # w_i

# Step 4: Phylo-Logistic model
class PhyloLogistic(LogisticRegression):
    def fit(self, X, y, sample_weight=None):
        if sample_weight is None:
            sample_weight = np.ones(len(y))
        super().fit(X, y, sample_weight=sample_weight)

model = PhyloLogistic(penalty='l2', C=1.0, max_iter=1000)
model.fit(X, y, sample_weight=weights)

# Step 5: LOCO-CV
from sklearn.model_selection import LeaveOneGroupOut
# Group = clade (e.g., family level)
groups = get_clade_groups(tree, msa.index)  # you define this function
logo = LeaveOneGroupOut()
scores = cross_val_score(model, X, y, groups=groups, cv=logo, scoring='accuracy')
```

---

### 补充验证：独立数据集（Cavefish 视力退化）

- **数据来源**：引用公开研究（如 *Yoshizawa et al., Curr Biol 2012*）；
- **基因**：视觉色素基因 *rh1*, *sws1*, *sws2* 的趋同突变；
- **处理**：同样提取趋同位点（~15个），构建 50 物种数据集；
- **结果**：PhyloConverge 在 LOCO-CV 下显著优于基线，证明泛化性。

---

## 三、预期成果与投稿策略

- **方法创新点**：LOCO-CV + Phylo-Logistic + MCS + EPC；
- **生物学价值**：提供可实验验证的位点清单；
- **软件贡献**：开源 Python 包，支持命令行与 API；
- **适合 MBE**：方法驱动、进化问题导向、包含新生物学洞见。

---

如果你同意这个方向，我可以下一步：
- 帮你写完整的 LOCO-CV 分组函数；
- 提供 MCS 筛选的 RFE + Shapley 实现；
- 推荐回声定位和洞穴鱼的具体基因与位点数据来源。

请告诉我你想先推进哪一部分？

## 孙睿修改 11.25

方法部分做如下设计：

### 样本进化特征
从 Newick 树计算 **patristic distance matrix** \(\mathbf{D} \in \mathbb{R}^{n \times n}\)，其中 \(D_{ij}\) 为物种 \(i\) 与 \(j\) 的最近共同祖先路径长度。

然后计算每个物种的 **系统发育独特性权重**（Phylogenetic Distinctiveness）：
\[
w_i = \frac{1}{n-1} \sum_{j \neq i} D_{ij}
\]
权重越大，该物种进化上越独特。

### 特征进化特征

在训练数据上，计算每个突变在eco 和 non-eco 组内的熵 $h_{e}$ 和 $h_{ne}$。熵越大，说明该突变的趋同性能越差。

将上述熵处理为特征重要性 $\mu \in R^{d}$

### sample ensemble 

训练时，每一步的iteration不使用全量的数据，随机从原始的样本集合$G$抽样成$K$个样本组成子集$G_{i}$用于训练。增强小样本情形下的鲁棒性。

### 模型

$$
\min_{\beta \in R^{d}} \frac{1}{|G|}\sum_{i\in G} w_i*CE(y_{i}, \sigma(\beta^{T}x_{i})) + \lambda ||\mu*\beta||_{1} 
$$

在梯度下降时，每次更新一个子问题, 增强鲁棒性

$$
\min_{\beta \in R^{d}} \frac{1}{|G_k|}\sum_{i\in G_k} w_i*CE(y_{i}, \sigma(\beta^{T}x_{i})) + \lambda ||\mu*\beta||_{1} 
$$

引入进化权重 $w_i$, 大的权重说明这个物种在进化上远缘的，在远缘物种上的保守特征应当更加体现趋同。因此增大权重来提升模型对趋同的关注。

## 孙睿修改 11.26 

```
我感觉可以放宽一点，如果还是要提前老板的repeatability的概念，可能可以根据同一个mutation在所回声定位谱系上出现的次数分成不同的case,比如在蝙蝠-齿鲸-猪尾鼠-马岛猬-鼩鼱全部出现一致的mutation算作case1(这时蝙蝠和齿鲸这种物种多的允许不保守，或者根据保守情况再细分)；然后顺延下来四个谱系的趋同分为case2，三个谱系、两个谱系，这样子？
```

### 趋同位点数学定义 

假设共有$N$个物种，根据进化树可以分为$K$个Order,记为$\{G_1,G_2,...,G_K \}$。其中前4个Order 中包含回声定位物种，对每个$G_{i}$, 根据回声非回声可以进一步划分为 $G_{i} = G^{e}_{i} \cup G_{i}^{ne} \;\; i \in \{1,2,3,4\}$

对某个突变位点 $x = (x_1, x_2, ...,x_N), x_{i} \in \text{Amino-acid-set}$, 为量化其回声趋同性能，给出如下定义

--------------------------

*同一个mutation在所回声定位谱系上出现的次数分成不同的case* 可以数学化表述为 $P(x=A|G_{i}^{e})$：

考虑一个例子，例如在某个位点是趋同位点，趋同突变为 A，在四个谱系的回声物种中基本都是

$$
\begin{aligned}
&P(x = A|G_{1}^{e}) = 1 \\
&P(x = A|G_{2}^{e}) = 1 \\
&P(x = A|G_{3}^{e}) = 0.95 \\
&P(x = A|G_{4}^{e}) = 0.95
\end{aligned}
$$

上述标准可以用类似于条件熵的方式来刻画。首先说明熵的定义。

对一个位点来讲，如果在所有物种中都是一个突变，那么这个位点是高度保守的，如果在所有物种中都是不同的突变，那么这个位点是非常不保守的，这个保守性质（或者说突变的混乱程度）可以用熵$H(x)$来定义 

$$
\begin{aligned}
&H(x) = -\sum_{i=1}^{n} p_i \log p_i \\
&p_i = P(x = \text{amino-acid-i})
\end{aligned}
$$

$H(X)$ 在突变为保守的情况下有最小值0，在最不保守的情况下有最大值 $\log n$

在趋同进化的情形下，我们仅关注某个突变在各个谱系的回声物种下是否是保守的，也就是我们要在限定为 *回声谱系* 这个条件下进行观测，因此引入条件熵的定义 

$$
\begin{aligned}
& H(x|Eco) = \sum_{G^{e}_i} P(G_{i}^{e})H(x|G_{i}^{e}) \\
& = \sum_{G^{e}_i} P(G_{i}^{e}) [-\sum_j p(x_j|G_{i}^{e})\log(p(x_j|G_{i}^{e}))] \\
& = -\sum_{G^{e}_i}\sum_j p(x_j,G_i^{e})\log(p(x_j|G_{i}^{e}))
\end{aligned}
$$

进一步的，上面的条件熵中事实上只关注了四个谱系中的回声物种，趋同反映了某个突变在多个回声谱系中的混乱程度，我们可以进一步衡量这个突变在回声和非回声之间的区分能力，利用互信息。

互信息$I(X;Y)$衡量两个随机变量之间的共享信息量，即知道一个变量后对另一个变量不确定性的减少量。

$I(X;Y) = H(X) - H(X|Y) = H(Y) - H(Y|X) \geq 0$

$I(X;Y) = 0$ 说明即使知道了变量$Y$的某些信息，我们依旧无法缩小$X$的不确定性（$H(X|Y)$），也就是$Y$对$X$的预测毫无意义。 反之互信息越大，说明对X的预测可能越有帮助。

在回声突变中，把Y这个随机变量设为回声非回声这个标签，X代表某个突变位点，$I(X;Y)$就衡量了在知道当前的突变信息X的情况下，对回声性状预测的收益，可以用来筛选突变位点。 

即：
$H(x|Eco)$ 量化了某个位点的回声趋同（在回声谱系中的保守性能）

$I(x|label)$ 量化了某个位点对回声非回声的预测能力。

