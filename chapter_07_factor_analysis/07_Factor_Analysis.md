# 第七章：因子分析

## 概述
本章介绍公共因子分析（Common Factor Analysis，CFA）的模型假设、估计与判读方法。因子分析通过少量潜在因子解释观测变量间的相关结构，常用于维度缩减、结构探索与问卷测量。

## 主要内容

### 7.1 公共因子模型与假设
- 模型形式：$X = \mu + \Lambda F + \varepsilon$，其中 $F$ 为潜在因子，$\varepsilon$ 为特殊因子。
- 假设：$E[F]=0,\ \operatorname{Cov}(F)=I$；$E[\varepsilon]=0,\ \operatorname{Cov}(\varepsilon)=\Psi$（对角）；$F$ 与 $\varepsilon$ 独立。
### 7.0 背景与基本定义
- 背景动机：当观测变量高度相关且可能受少量潜在因素共同驱动时，用低维潜在因子刻画相关结构，减少维度并提升解释性。
- 因子分析的核心目标：找到少量潜在因子，使得观测变量的协方差大部分由公共因子解释，剩余噪声用特殊因子表示。
- 定义（探索性公共因子分析）：假定 $p$ 维观测向量 $X$ 可表示为
	$$X = \mu + \Lambda F + \varepsilon$$
	其中 $F$ 为 $m$ 维潜在因子（$m \ll p$），$\Lambda$ 为 $p \times m$ 载荷矩阵，$\varepsilon$ 为特殊因子。
- 与 PCA 的区别：PCA 最大化总方差，因子分析只解释公共方差并显式保留特殊方差；PCA 不含噪声项，因子分析含 $\varepsilon$。

- 协方差分解：$\Sigma = \Lambda \Lambda^T + \Psi$。

### 7.2 方差分解与共同度
- 共同度（communality）：$h_i^2 = \sum_j \lambda_{ij}^2$，表示变量 $i$ 被公共因子解释的方差。

### 7.1.1 正交因子模型（Orthogonal FA）
- 定义：因子之间协方差为零（$\operatorname{Cov}(F)=I$），特殊因子互不相关且与 $F$ 独立（$\operatorname{Cov}(\varepsilon)=\Psi$ 为对角）。
- 性质 1（协方差分解）：$\Sigma = \Lambda \Lambda^T + \Psi$。证明：
	$$\operatorname{Cov}(X) = \operatorname{Cov}(\Lambda F + \varepsilon) = \Lambda \operatorname{Cov}(F) \Lambda^T + \operatorname{Cov}(\varepsilon) = \Lambda \Lambda^T + \Psi$$
	关键在于 $F$ 与 $\varepsilon$ 独立，且 $\Psi$ 为对角表示特殊方差。
- 性质 2（相关矩阵下的方差分解）：若对 $X$ 标准化使对角为 1，则总方差为 $p$，公共方差为 $\sum_i h_i^2$，特殊方差为 $\sum_i \psi_i$，且 $\sum_i h_i^2 + \sum_i \psi_i = p$。
- 性质 3（旋转不变性）：若 $Q$ 为 $m \times m$ 正交矩阵，则 $\Lambda Q$ 与 $Q^T F$ 给出等价模型，拟合的 $\Sigma$ 不变，但载荷的稀疏性与解释性可变。

### 7.1.2 证明细节（协方差分解与正交性）
- 目标：给出 $\Sigma = \Lambda \Lambda^T + \Psi$ 的推导与正交假设的作用。
- 证明：
	1) 由 $X = \mu + \Lambda F + \varepsilon$ 得 $X - \mu = \Lambda F + \varepsilon$。
	2) $\operatorname{Cov}(X) = E[(X-\mu)(X-\mu)^T] = E[(\Lambda F + \varepsilon)(\Lambda F + \varepsilon)^T]$。
	3) 展开得 $\Lambda E[FF^T] \Lambda^T + E[\Lambda F \varepsilon^T] + E[\varepsilon F^T \Lambda^T] + E[\varepsilon \varepsilon^T]$。
	4) 因 $F$ 与 $\varepsilon$ 独立且均值为 0，交叉项为 0，$E[FF^T]=I$，$E[\varepsilon \varepsilon^T]=\Psi$ 对角，故得结论。
- 正交假设的作用：确保因子间协方差为 0，使载荷之间的解释互不重叠；若允许斜交，需在 $\operatorname{Cov}(F)=\Phi$ 的条件下分解 $\Sigma = \Lambda \Phi \Lambda^T + \Psi$。

### 7.1.3 简单例子（3 变量，1 因子）
- 设观测变量 $X=(X_1,X_2,X_3)^T$，单因子模型 $m=1$，$\Lambda = (0.8, 0.7, 0.6)^T$，$\Psi = \operatorname{diag}(0.2, 0.3, 0.4)$。
- 协方差分解：
	$$\Sigma = \Lambda \Lambda^T + \Psi = \begin{pmatrix}0.64&0.56&0.48\\0.56&0.49&0.42\\0.48&0.42&0.36\end{pmatrix} + \begin{pmatrix}0.2&0&0\\0&0.3&0\\0&0&0.4\end{pmatrix} = \begin{pmatrix}0.84&0.56&0.48\\0.56&0.79&0.42\\0.48&0.42&0.76\end{pmatrix}$$
- 共同度：$h_1^2=0.64,\ h_2^2=0.49,\ h_3^2=0.36$；特殊方差 $\psi_1=0.2,\ \psi_2=0.3,\ \psi_3=0.4$。
- 相关矩阵视角：若再将 $\Sigma$ 标准化，可得到相关矩阵下的载荷（等价于对 $X$ 先标准化再建模）。

- 特殊方差：$\psi_i$，未被公共因子解释的部分。
- 总方差：$\sigma_i^2 = h_i^2 + \psi_i$，相关矩阵下总方差为 1。

### 7.3 模型识别与旋转

#### 7.3.1 载荷矩阵的不唯一性

**命题**：在因子模型 $X = \mu + \Lambda F + \varepsilon$ 中，若 $Q$ 为任意 $m \times m$ 正交矩阵（$Q^T Q = I$），则以下两组参数给出完全相同的协方差矩阵：

- 原始参数：$(\Lambda, F, \Psi)$
- 旋转参数：$(\Lambda^* = \Lambda Q, F^* = Q^T F, \Psi)$

即 $\Lambda \Lambda^T + \Psi = \Lambda^* {\Lambda^*}^T + \Psi$。

**证明**：

给定正交矩阵 $Q$，令 $\Lambda^* = \Lambda Q$，$F^* = Q^T F$，则

$$X = \mu + \Lambda F + \varepsilon = \mu + \Lambda (QQ^T) F + \varepsilon = \mu + (\Lambda Q)(Q^T F) + \varepsilon = \mu + \Lambda^* F^* + \varepsilon$$

检验新因子的性质：
1. $E[F^*] = E[Q^T F] = Q^T E[F] = 0$
2. $\operatorname{Cov}(F^*) = \operatorname{Cov}(Q^T F) = Q^T \operatorname{Cov}(F) Q = Q^T I Q = I$（因 $Q$ 正交）
3. $F^*$ 与 $\varepsilon$ 独立（线性变换保持独立性）

计算协方差：
$$\Lambda^* {\Lambda^*}^T = (\Lambda Q)(\Lambda Q)^T = \Lambda Q Q^T \Lambda^T = \Lambda \Lambda^T$$

因此
$$\Sigma = \Lambda^* {\Lambda^*}^T + \Psi = \Lambda \Lambda^T + \Psi$$

两组参数给出相同的协方差结构，故载荷矩阵不唯一。✓

**几何解释**：因子空间可任意旋转而不改变拟合的协方差，类似坐标系的选择不影响点的相对位置。

#### 7.3.2 尺度不变性

**命题**：若对因子进行尺度变换，载荷也相应调整，则协方差不变。具体地，设 $D$ 为 $m \times m$ 可逆对角矩阵，令

- $\Lambda^* = \Lambda D$
- $F^* = D^{-1} F$

则 $\Lambda^* {\Lambda^*}^T = \Lambda D D \Lambda^T \neq \Lambda \Lambda^T$（一般不相等），但若同时调整因子协方差为 $\operatorname{Cov}(F^*) = D^{-1} D^{-1} = D^{-2}$（不再是单位矩阵），则模型不满足标准正交假设。

**标准化约束下的尺度不变性**：

在正交因子模型中，为保证识别性，通常约束 $\operatorname{Cov}(F) = I$（因子标准化）。此时尺度变换必须与正交旋转结合：

- 若 $\Lambda^* = \Lambda D Q$（尺度 + 旋转），$F^* = Q^T D^{-1} F$，需满足 $\operatorname{Cov}(F^*) = I$。
- 这要求 $Q^T D^{-1} (D^{-1})^T Q = Q^T D^{-2} Q = I$，即 $D^2 = I$，故 $D = \pm I$（只有符号翻转）。

**结论**：在标准正交因子模型中，因子的符号可翻转（$F \to -F$，$\Lambda \to -\Lambda$），协方差不变；更一般的尺度变换需放宽正交约束（斜交模型）。

**证明（符号翻转）**：

取 $D = -I$（对第 $j$ 个因子翻转符号），则
$$\Lambda^* = \Lambda \cdot \operatorname{diag}(\pm 1), \quad F^* = \operatorname{diag}(\pm 1) F$$

显然 $\operatorname{Cov}(F^*) = I$，且
$$\Lambda^* {\Lambda^*}^T = \Lambda \operatorname{diag}(\pm 1)^2 \Lambda^T = \Lambda \Lambda^T$$

协方差不变，故因子符号任意（每个因子可独立翻转）。✓

#### 7.3.3 识别约束与旋转方法

**识别策略**：为唯一确定 $\Lambda$，需施加额外约束，常见方法：

1. **对 $\Lambda$ 施加结构约束**（如上三角形式，或指定某些元素为 0）。
2. **正交旋转**：保持 $Q^T Q = I$，选择使载荷稀疏或符合简单结构的 $Q$（如 Varimax 最大化载荷平方的方差）。
3. **斜交旋转**：允许因子相关（$\operatorname{Cov}(F^*) = \Phi \neq I$），用 Promax、Oblimin 等准则优化解释性。

**旋转不变量**：
- 共同度 $h_i^2 = \sum_j \lambda_{ij}^2$ 在正交旋转下不变（因 $\sum_j \lambda_{ij}^{*2} = \sum_{jk} \lambda_{ik} Q_{kj} \lambda_{ik} Q_{kj} = \sum_k \lambda_{ik}^2$ 当 $Q$ 正交时）。
- 总方差贡献 $\sum_i h_i^2$ 不变。
- 拟合的协方差 $\Sigma$ 不变。

**应用建议**：初始解（PCA/PAF）通常不易解释，旋转后的载荷稀疏性更强，便于命名因子（如问卷维度）。

### 7.4 参数估计方法
本节给出三类常用估计：主成分法（PCA 初始解）、主因子法（PAF/主轴因子）、极大似然法（ML）。

#### 7.4.1 主成分法（PCA 初始解）
- **思想**：用相关矩阵 $R$ 的前 $m$ 个特征值-特征向量给出初始载荷，忽略特殊方差（相当于假设 $\Psi = 0$）。
- **计算**：令 $R = P\Lambda P^T$，取前 $m$ 个特征值 $\lambda_1 \ge \cdots \ge \lambda_m$ 与特征向量 $P_m$，给出
	$$\hat \Lambda_{\text{PCA}} = P_m \Lambda_m^{1/2}$$
	其中 $\Lambda_m = \operatorname{diag}(\lambda_1,\ldots,\lambda_m)$。
- **性质与局限**：
	- 解释总方差最大，但未显式分离特殊方差，常作为迭代算法的初值。
	- 若后续需估计 $\Psi$，可令 $\hat \psi_i = 1 - \sum_{j=1}^m \hat \lambda_{ij}^2$（相关矩阵下）。

#### 7.4.2 主因子法（PAF/主轴因子）
- **思想**：先用对角主值近似特殊方差，再用调整后的协方差矩阵提取因子；迭代更新共同度与载荷，收敛到自洽解。
- **步骤**：
	1) 取相关矩阵对角线的初始共同度估计（如 $h_i^2 = 1$，或用最大相关系数平方，或用 SMC：$1 - 1/R_{ii}^{-1}$）。
	2) 构造 $R^{(0)} = R$，将对角线替换为 $h_i^{2(0)}$ 得 $R_c^{(0)}$。
	3) 对 $R_c^{(k)}$ 做特征分解，取前 $m$ 个特征对得到载荷 $\Lambda^{(k)}$。
	4) 更新共同度 $h_i^{2(k+1)} = \sum_{j=1}^m (\lambda_{ij}^{(k)})^2$，将其放回对角线形成 $R_c^{(k+1)}$，迭代至收敛。
- **性质与解释**：
	- 保留公共方差，逐步剔除特殊方差；适合探索性因子分析常用默认算法。
	- 若收敛，得到的 $\Lambda$ 与 $\Psi$ 满足 $R \approx \Lambda \Lambda^T + \Psi$，$\Psi$ 为对角。

#### 7.4.3 极大似然法（ML）
- **模型假设**：观测 $X \sim N_p(\mu, \Sigma)$，$\Sigma = \Lambda \Lambda^T + \Psi$，$\Psi$ 对角且正定。
- **目标函数**（样本相关矩阵 $R$）：
	$$\ell(\Lambda, \Psi) = -\log|\Lambda \Lambda^T + \Psi| - \operatorname{tr}\big((\Lambda \Lambda^T + \Psi)^{-1} R\big)$$
	最大化对数似然等价于最小化上式（忽略常数与样本量系数）。
- **一阶条件**：对 $\Lambda$、$\Psi$ 求偏导并令零，可得到
	$$(\Lambda \Lambda^T + \Psi)^{-1} R (\Lambda \Lambda^T + \Psi)^{-1} \Lambda = (\Lambda \Lambda^T + \Psi)^{-1} \Lambda$$
	显式解通常不可得，需数值迭代（如 Fisher scoring / EM）。
- **算法与判定**：
	- 数值实现常用牛顿-Raphson 或基于期望-最大化的近似迭代；需保持 $\Psi$ 正定。
	- 可进行似然比检验（LRT）检验因子数目：
		$$\chi^2 = n\Big(\log|\hat\Sigma| - \log|R| + \operatorname{tr}(R \hat\Sigma^{-1}) - p\Big)$$
		在大样本下近似 $\chi^2$ 分布，自由度 $= \tfrac12\big((p-m)^2 - (p+m)\big)$（需 $p>m$）。
- **优点**：在正态假设下效率高，可得标准误与显著性检验；缺点是对初值与局部最优敏感。

#### 7.4.4 小结与应用建议
- PCA 初始解：快速、稳健，用作后续算法初值或粗略解释；不估计 $\Psi$。
- PAF：常用探索性方法，显式分解公共/特殊方差，较少依赖分布假设。
- ML：在正态性满足且样本量足够时提供可检验的统计推断；需关注收敛与 Heywood 案例。

### 7.5 因子数目的确定
- 特征值准则（>1）、碎石图、并行分析（parallel analysis）。
- 拟合指标与信息准则：AIC/ BIC、残差平方和、对数似然差检验。
- 领域解释与可解释性同样重要。

### 7.6 因子得分与应用
- 因子得分估计：回归法（Thomson 回归）、Bartlett 法、Anderson-Rubin 法（正交得分）。
- 因子得分用于聚类、回归、预测或构造综合评价指标。
- 与量表/问卷结合：检验维度结构，筛选或修订题目。

### 7.7 模型检验与诊断
- KMO 取样适度检验、Bartlett 球形检验（是否适合因子分析）。
- 残差相关矩阵、拟合优度统计量（ML 下的卡方检验）、因子载荷显著性。
- 共线性与 Heywood 案例（估计的 $\psi_i < 0$）处理：调整因子数、约束或换算法。

### 7.8 因子分析与 PCA 的比较
- 目标：PCA 最大化总方差解释；因子分析关注公共方差结构。
- 模型：PCA 无显式误差项；因子分析显式建模特殊方差。
- 应用：PCA 常作降维/压缩；因子分析用于潜在结构和测量模型。

## 学习目标
- [ ] 理解公共因子模型的假设与协方差分解。
- [ ] 会计算共同度、特殊方差并解释载荷矩阵。
- [ ] 能选择因子数目并进行旋转以提升可解释性。
- [ ] 了解 ML、PAF 等常见估计与因子得分求法。
- [ ] 能比较 PCA 与因子分析的差异与适用场景。

## 参考资源
- Harman, H. H. (1976). Modern Factor Analysis.
- Fabrigar, L. R., & Wegener, D. T. (2011). Exploratory Factor Analysis.
