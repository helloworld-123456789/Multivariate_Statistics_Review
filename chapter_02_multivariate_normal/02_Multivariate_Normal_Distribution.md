# 第二章：多元正态分布

## 概述
本章系统介绍多元统计分析的理论基础，从随机向量的基本性质出发，深入讲解多元正态分布的定义、性质和相关应用。多元正态分布是许多多元统计方法的假设基础，掌握其完整的理论体系对后续的参数估计、假设检验和判别分析至关重要。

## 主要内容

### 2.1 随机向量及其数字特征（已展开）
- 随机向量的基本定义与联合分布
- 数学期望、协方差矩阵、相关系数矩阵的定义与性质
- 线性变换的均值和协方差
- 二次型的期望与证明
- 协方差矩阵的对称半正定性与平方根矩阵
- 不相关与独立的概念
- 全方差公式与条件期望性质

### 2.2 多元正态分布（已展开）
- 三种等价定义：随机变量构造、特征函数、线性组合
- 多元正态密度函数与 Mahalanobis 距离
- 等密度椭球体的几何解释
- 标准化与随机向量的生成方法

### 2.3 多元正态分布的性质（已展开）
- 线性组合的正态性及其充要条件（完整证明）
- 独立多元正态的可加性（证明）
- 二次型服从卡方分布的证明
- 边际分布保持正态性
- 条件分布的均值与方差公式（不依赖于给定值的形式）
- 不相关与独立的等价性（多元正态的特有性质）
- 独立性的充要条件判定

### 2.4 偏相关系数（已展开）
- 偏相关系数的两种定义（精度矩阵形式与回归残差形式）
- 与精度矩阵的关系与推导
- 特殊情况：三变量的偏相关计算公式
- 性质与应用（回归诊断、因果推断、图模型）
- 与简单相关系数的对比与几何意义

### 2.5 矩阵多元正态分布（已展开）
- 矩阵随机变量的定义与参数含义
- 向量化与 Kronecker 乘积的关系
- 线性变换的不变性
- 边际与条件分布
- Wishart 分布的定义、密度函数与性质
- Hotelling T² 分布与 F 分布的关系
- 应用于多元假设检验与方差分析

---

## 2.1 随机向量及其数字特征

#### 2.1.1 基本定义
- 随机向量：$X = (X_1, \ldots, X_p)^T$，联合分布由联合密度 $f_X(x)$（或联合分布函数）描述。
- 数学期望：$E[X] = (E[X_1], \ldots, E[X_p])^T$，记为 $\mu$。
- 协方差矩阵：$\operatorname{Cov}(X) = E[(X-\mu)(X-\mu)^T] = \Sigma$，对称半正定。
- 相关系数矩阵：$R = D^{-1/2} \Sigma D^{-1/2}$，其中 $D = \operatorname{diag}(\Sigma)$。

#### 2.1.2 线性变换性质
- 若 $Y = A X + b$（$A$ 为常数矩阵，$b$ 为常数向量），则
	- $E[Y] = A\mu + b$
	- $\operatorname{Cov}(Y) = A \Sigma A^T$
- 对任意向量 $c$，标量线性组合 $c^T X$ 的均值与方差：
	- $E[c^T X] = c^T \mu$
	- $\operatorname{Var}(c^T X) = c^T \Sigma c$

#### 2.1.2.1 二次型的期望（常用结论）
- 对任意常数矩阵 $A$：
	$$E[X^T A X] = \operatorname{tr}(A\Sigma) + \mu^T A \mu$$
- 若再取 $A = I$，可得 $E[\|X\|_2^2] = \operatorname{tr}(\Sigma) + \|\mu\|_2^2$。

**证明思路**：
1. 写成迹形式：$X^T A X = \operatorname{tr}(X^T A X) = \operatorname{tr}(A X X^T)$。
2. 取期望：$E[X X^T] = \Sigma + \mu \mu^T$。
3. 代入并用迹的线性性：$E[X^T A X] = \operatorname{tr}(A(\Sigma + \mu \mu^T)) = \operatorname{tr}(A\Sigma) + \operatorname{tr}(A\mu \mu^T) = \operatorname{tr}(A\Sigma) + \mu^T A \mu$。

#### 2.1.2.2 协方差矩阵的对称半正定性质
- 对称性：$\Sigma = E[(X-\mu)(X-\mu)^T]$，显然 $\Sigma^T = \Sigma$。
- 半正定：对任意向量 $c$，
	$$c^T \Sigma c = c^T E[(X-\mu)(X-\mu)^T] c = E[(c^T(X-\mu))^2] \ge 0$$
	故 $\Sigma$ 是对称半正定。

#### 2.1.2.3 协方差的开方矩阵也是半正定
- 若 $\Sigma$ 为对称半正定，则存在唯一对称半正定的平方根 $\Sigma^{1/2}$ 使得 $\Sigma = \Sigma^{1/2} \Sigma^{1/2}$（由谱分解构造）。
- 由谱分解 $\Sigma = P\Lambda P^T$，取 $\Lambda^{1/2} = \operatorname{diag}(\sqrt{\lambda_i}) \ge 0$，定义 $\Sigma^{1/2} = P\Lambda^{1/2} P^T$，则
	- $(\Sigma^{1/2})^T = \Sigma^{1/2}$
	- 对任意向量 $c$，$c^T \Sigma^{1/2} c = (P^T c)^T \Lambda^{1/2} (P^T c) = \sum_i \sqrt{\lambda_i} (p_i^T c)^2 \ge 0$
	因此平方根矩阵同样对称半正定。

#### 2.1.3 不相关与独立
- 不相关：$\operatorname{Cov}(X_i, X_j) = 0$；对称矩阵 $\Sigma$ 的非对角元为协方差。
- 独立一定不相关；反之仅在特殊分布（如多元正态）下成立。

#### 2.1.4 方差分解（全方差公式）
- 对随机向量 $X$、随机变量 $Y$：
	$$\operatorname{Cov}(X) = E[\operatorname{Cov}(X\mid Y)] + \operatorname{Cov}(E[X\mid Y])$$
	对标量 $Z$：
	$$\operatorname{Var}(Z) = E[\operatorname{Var}(Z\mid Y)] + \operatorname{Var}(E[Z\mid Y])$$

#### 2.1.5 条件期望与条件方差（常用结论）
- 对任意常数矩阵 $A$、向量 $b$：$E[AX+b \mid Y] = A\,E[X\mid Y] + b$。
- 对标量 $c^T X$：$\operatorname{Var}(c^T X \mid Y) = c^T \operatorname{Cov}(X\mid Y) c$。

#### 2.1.6 常用小结论（便于后续推导）
- 对块向量 $X = (X_1^T, X_2^T)^T$，协方差可写为
	$$\Sigma = \begin{pmatrix} \Sigma_{11} & \Sigma_{12} \\ \Sigma_{21} & \Sigma_{22} \end{pmatrix}, \quad \Sigma_{12} = \Sigma_{21}^T$$
- 线性组合协方差：$\operatorname{Cov}(A X, B X) = A \Sigma B^T$。
- 若 $X_1, X_2$ 独立，则 $\Sigma_{12} = 0$；反之未必。
- 相关系数矩阵的对角线恒为 1，且是半正定矩阵。

---

## 2.2 多元正态分布

#### 2.2.1 定义方式一：随机变量构造

若 $Z = (Z_1, \ldots, Z_p)^T$ 是 $p$ 个独立的标准正态随机变量，$\mu$ 是常向量，$A$ 是 $p \times p$ 矩阵，定义
$$X = A Z + \mu$$
则称 $X$ 服从**多元正态分布**，记为 $X \sim N_p(\mu, \Sigma)$，其中 $\Sigma = AA^T$ 为协方差矩阵。

这个定义表明：多元正态分布本质是独立一元正态的线性组合。

#### 2.2.2 定义方式二：特征函数

若随机向量 $X$ 的特征函数为
$$\phi_X(t) = E[e^{it^T X}] = \exp\left(it^T \mu - \frac{1}{2}t^T \Sigma t\right), \quad t \in \mathbb{R}^p$$
则 $X$ 服从**多元正态分布** $N_p(\mu, \Sigma)$，其中 $\mu$ 是均值向量，$\Sigma$ 是（对称半正定的）协方差矩阵。

**优势**：直接从特征函数确定分布参数，易于推导分布的性质。

#### 2.2.3 定义方式三：线性组合分布

若随机向量 $X = (X_1, \ldots, X_p)^T$ 满足：对任意向量 $c = (c_1, \ldots, c_p)^T$，一元随机变量 $c^T X = \sum_{i=1}^p c_i X_i$ 都服从一元正态分布，则称 $X$ 服从**多元正态分布**。

**几何意义**：多元正态分布的关键特征就是任意线性组合均为一元正态。

#### 2.2.4 密度函数（当 $\Sigma$ 可逆时）

当协方差矩阵 $\Sigma$ 可逆时，$X \sim N_p(\mu, \Sigma)$ 的概率密度函数为
$$f_X(x) = (2\pi)^{-p/2} |\Sigma|^{-1/2} \exp\left(-\frac{1}{2}(x-\mu)^T \Sigma^{-1} (x-\mu)\right), \quad x \in \mathbb{R}^p$$

其中：
- $(x-\mu)^T \Sigma^{-1} (x-\mu)$ 是 **Mahalanobis距离的平方**，度量 $x$ 距 $\mu$ 的"标准化"距离。
- 密度函数在 $x = \mu$ 处达到最大值 $(2\pi)^{-p/2} |\Sigma|^{-1/2}$。
- 等密度曲面为椭球体：$(x-\mu)^T \Sigma^{-1}(x-\mu) = c^2$。

#### 2.2.5 标准化与生成

**标准化**：令 $Z = \Sigma^{-1/2}(X - \mu)$，则 $Z \sim N_p(0, I_p)$（标准多元正态）。

**生成**：反之，若 $Z \sim N_p(0, I_p)$，取 $X = \Sigma^{1/2} Z + \mu$，则 $X \sim N_p(\mu, \Sigma)$。

---

## 2.3 多元正态分布的性质

#### 2.3.1 线性组合的正态性

**命题**：$X \sim N_p(\mu, \Sigma)$ 的充要条件是对任意向量 $c \in \mathbb{R}^p$，有 $c^T X \sim N(c^T \mu, c^T \Sigma c)$。

**证明**：

*充分性*（$\Rightarrow$）：
设 $X \sim N_p(\mu, \Sigma)$，则存在标准正态向量 $Z$ 和矩阵 $A$ 使 $X = AZ + \mu$。
对任意 $c$，有
$$c^T X = c^T A Z + c^T \mu$$
这是独立标准正态的线性组合，故为一元正态，其均值为 $c^T \mu$，方差为 $\|A^T c\|^2 = c^T A A^T c = c^T \Sigma c$。

*必要性*（$\Leftarrow$）：
若对所有 $c$ 都有 $c^T X \sim N(c^T \mu, c^T \Sigma c)$，则对任意 $t \in \mathbb{R}^p$，
$$E[e^{it^T X}] = E[e^{i(t)^T X}] = \exp\left(it^T \mu - \frac{1}{2}t^T \Sigma t\right)$$
这恰为多元正态的特征函数。故 $X \sim N_p(\mu, \Sigma)$。 ✓

#### 2.3.2 可加性（独立正态的可加性）

**命题**：若 $X_1 \sim N_p(\mu_1, \Sigma_1)$ 和 $X_2 \sim N_p(\mu_2, \Sigma_2)$ 独立，则
$$X_1 + X_2 \sim N_p(\mu_1 + \mu_2, \Sigma_1 + \Sigma_2)$$

**证明**：
由定义方式一，设 $X_1 = A_1 Z_1 + \mu_1$，$X_2 = A_2 Z_2 + \mu_2$，其中 $Z_1, Z_2$ 独立标准正态，$A_1 A_1^T = \Sigma_1$，$A_2 A_2^T = \Sigma_2$。

则
$$X_1 + X_2 = A_1 Z_1 + A_2 Z_2 + (\mu_1 + \mu_2)$$
令 $A = (A_1 \mid A_2)$（$p \times 2p$ 矩阵），$Z = (Z_1^T, Z_2^T)^T$，则
$$X_1 + X_2 = A Z + (\mu_1 + \mu_2)$$
其协方差矩阵为
$$AA^T = A_1 A_1^T + A_2 A_2^T = \Sigma_1 + \Sigma_2$$
故 $X_1 + X_2 \sim N_p(\mu_1 + \mu_2, \Sigma_1 + \Sigma_2)$。 ✓

#### 2.3.3 二次型的卡方分布

**命题**：若 $X \sim N_p(\mu, \Sigma)$，$\Sigma$ 可逆，则
$$(X-\mu)^T \Sigma^{-1} (X-\mu) \sim \chi_p^2$$

**证明**：
标准化 $Z = \Sigma^{-1/2}(X - \mu)$，则 $Z \sim N_p(0, I_p)$，即各分量 $Z_i$ 独立标准正态。

由二次型的定义，
$$(X-\mu)^T \Sigma^{-1} (X-\mu) = Z^T Z = \sum_{i=1}^p Z_i^2$$

每个 $Z_i^2 \sim \chi_1^2$，且相互独立，故
$$\sum_{i=1}^p Z_i^2 \sim \chi_p^2$$

即 $(X-\mu)^T \Sigma^{-1}(X-\mu) \sim \chi_p^2$。 ✓

**推论**：若 $X_1, \ldots, X_n$ 独立同分布 $N_p(\mu, \Sigma)$，且样本协方差矩阵为 $S$，则 $n(S)$ 的二次型在适当的标准化下仍近似服从卡方分布（大样本）。

#### 2.3.4 边际分布

**命题**：若 $X = (X_1^T, X_2^T)^T \sim N_p(\mu, \Sigma)$，其中 $X_1$ 是 $p_1$ 维，$X_2$ 是 $p_2$ 维（$p_1 + p_2 = p$），写作
$$\mu = \begin{pmatrix} \mu_1 \\ \mu_2 \end{pmatrix}, \quad \Sigma = \begin{pmatrix} \Sigma_{11} & \Sigma_{12} \\ \Sigma_{21} & \Sigma_{22} \end{pmatrix}$$
则边际分布为
$$X_1 \sim N_{p_1}(\mu_1, \Sigma_{11}), \quad X_2 \sim N_{p_2}(\mu_2, \Sigma_{22})$$

**证明思路**：
由定义方式一，$X = AZ + \mu$，其中 $Z$ 标准正态。将 $A$ 和 $\mu$ 分块，则 $X_1 = A_1 Z + \mu_1$，其中 $A_1 A_1^T = \Sigma_{11}$。由定义方式一，$X_1 \sim N_{p_1}(\mu_1, \Sigma_{11})$。同理 $X_2 \sim N_{p_2}(\mu_2, \Sigma_{22})$。

**关键性质**：多元正态的任何边际都仍是多元正态（退化为一元时就是一元正态）。

#### 2.3.5 条件分布

**命题**：设 $X = (X_1^T, X_2^T)^T \sim N_p(\mu, \Sigma)$，其中 $X_1$ 是 $p_1$ 维，$X_2$ 是 $p_2$ 维，记
$$\mu = \begin{pmatrix} \mu_1 \\ \mu_2 \end{pmatrix}, \quad \Sigma = \begin{pmatrix} \Sigma_{11} & \Sigma_{12} \\ \Sigma_{21} & \Sigma_{22} \end{pmatrix}$$
则给定 $X_2 = x_2$ 时，$X_1$ 的条件分布为多元正态分布
$$X_1 \mid X_2 = x_2 \sim N_{p_1}(\mu_{1\cdot 2}, \Sigma_{1\cdot 2})$$
其中
- **条件均值**：$\mu_{1\cdot 2} = \mu_1 + \Sigma_{12} \Sigma_{22}^{-1} (x_2 - \mu_2)$
- **条件协方差矩阵**：$\Sigma_{1\cdot 2} = \Sigma_{11} - \Sigma_{12} \Sigma_{22}^{-1} \Sigma_{21}$

**关键观察**：
1. 条件均值是 $x_2$ 的线性函数；
2. 条件协方差 $\Sigma_{1\cdot 2}$ 与 $x_2$ 无关（不依赖于给定值）。

**证明思路**（利用分块高斯消元）：

考虑对 $X_1, X_2$ 进行线性变换：令 $Y_1 = X_1 - \mu_1$，$Y_2 = X_2 - \mu_2$，则 $(Y_1^T, Y_2^T)^T$ 有零均值和协方差
$$\begin{pmatrix} \Sigma_{11} & \Sigma_{12} \\ \Sigma_{21} & \Sigma_{22} \end{pmatrix}$$

进行分块消元：定义 $Z_1 = Y_1 - \Sigma_{12} \Sigma_{22}^{-1} Y_2$，则 $Z_1$ 与 $Y_2$ 独立，且
$$Z_1 \mid Y_2 = y_2 = Y_1 - \Sigma_{12} \Sigma_{22}^{-1} y_2$$

因此
$$X_1 \mid X_2 = x_2 = Z_1 + \mu_1 + \Sigma_{12} \Sigma_{22}^{-1} (x_2 - \mu_2) \sim N_{p_1}(\mu_1 + \Sigma_{12} \Sigma_{22}^{-1}(x_2-\mu_2), \Sigma_{11} - \Sigma_{12}\Sigma_{22}^{-1}\Sigma_{21})$$

即得所求结论。 ✓

**应用实例**：

给定身高 $X_2$，预测体重 $X_1$ 的分布；条件协方差反映了在已知身高条件下的体重变异性。

#### 2.3.6 独立性的充要条件

**命题**：设 $X = (X_1^T, X_2^T)^T \sim N_p(\mu, \Sigma)$ 且协方差分块如前，则以下三个命题等价：

(i) $X_1$ 与 $X_2$ 独立；
(ii) $\Sigma_{12} = 0$（即 $\Sigma_{21} = 0$）；
(iii) $X_1$ 与 $X_2$ 不相关。

**证明**：

**(i) $\Rightarrow$ (ii)**：若 $X_1, X_2$ 独立，则 $\operatorname{Cov}(X_1, X_2) = E[(X_1 - \mu_1)(X_2 - \mu_2)^T] = 0$，即 $\Sigma_{12} = 0$。

**(ii) $\Rightarrow$ (iii)**：$\Sigma_{12} = 0$ 意味着 $X_1$ 与 $X_2$ 的协方差为零，故不相关。

**(iii) $\Rightarrow$ (i)**：若 $X_1, X_2$ 不相关，则 $\Sigma_{12} = 0$。此时条件分布变为
$$X_1 \mid X_2 = x_2 \sim N_{p_1}(\mu_1, \Sigma_{11})$$
即条件分布与 $x_2$ 无关，只取决于 $X_1$ 本身的边际分布。故 $X_1$ 独立于 $X_2$。 ✓

**关键推论**：

对于多元正态分布，**不相关 $\Leftrightarrow$ 独立**。这是多元正态分布的一个独特性质，对一般分布不成立。

**进一步结论**：

- 若 $X \sim N_p(\mu, \Sigma)$，且 $\Sigma$ 为对角矩阵（各分量不相关），则各分量 $X_1, \ldots, X_p$ 相互独立。
- 若 $\Sigma$ 的某个 $p_1 \times p_2$ 子块为零，对应的两组分量独立。

---

## 2.4 偏相关系数

#### 2.4.1 动机与定义

**问题**：在多个变量中，两个变量 $X_i$ 和 $X_j$ 的相关性可能受其他变量的影响。我们希望衡量在**排除其他变量的影响**之后，$X_i$ 与 $X_j$ 之间的**直接**相关性。

**定义**：设 $X = (X_1, \ldots, X_p)^T$ 的协方差矩阵为 $\Sigma$，精度矩阵（逆协方差矩阵）为 $\Omega = \Sigma^{-1} = (\omega^{ij})$。则 $X_i$ 与 $X_j$ 的**偏相关系数**定义为
$$\rho_{ij \cdot \text{others}} = -\frac{\omega^{ij}}{\sqrt{\omega^{ii} \omega^{jj}}}$$

其中 $\omega^{ii}, \omega^{jj}, \omega^{ij}$ 分别是 $\Omega$ 的 $(i,i), (j,j), (i,j)$ 元素。

**另一种等价定义**（基于回归残差）：

固定除 $X_i, X_j$ 外的所有其他变量，对 $X_i$ 和 $X_j$ 分别进行对其他变量的线性回归，得到残差 $\varepsilon_i$ 和 $\varepsilon_j$。则偏相关系数等于 $\varepsilon_i$ 与 $\varepsilon_j$ 的相关系数。

#### 2.4.2 基于回归的解释与计算

设 $X = (X_1, \ldots, X_p)^T$，将其分解为 $(X_i, X_j, X_{-\{i,j\}})$。

**第一步**：对 $X_i$ 进行关于 $X_{-\{i,j\}}$ 的线性回归，得到
$$X_i = \alpha_i + B_i X_{-\{i,j\}} + \varepsilon_i$$
其中 $\varepsilon_i$ 是残差，$\operatorname{Cov}(\varepsilon_i, X_{-\{i,j\}}) = 0$。

**第二步**：同样对 $X_j$ 进行回归，得到
$$X_j = \alpha_j + B_j X_{-\{i,j\}} + \varepsilon_j$$

**第三步**：偏相关系数为
$$\rho_{ij \cdot \text{others}} = \operatorname{Corr}(\varepsilon_i, \varepsilon_j)$$

**计算公式**（$p=3$ 时的特例）：

若 $X = (X_1, X_2, X_3)^T$，相关系数矩阵为
$$R = \begin{pmatrix} 1 & r_{12} & r_{13} \\ r_{12} & 1 & r_{23} \\ r_{13} & r_{23} & 1 \end{pmatrix}$$

则 $X_1$ 与 $X_2$ 的偏相关系数（排除 $X_3$ 的影响）为
$$\rho_{12 \cdot 3} = \frac{r_{12} - r_{13} r_{23}}{\sqrt{(1 - r_{13}^2)(1 - r_{23}^2)}}$$

#### 2.4.3 与精度矩阵的关系

**命题**：若 $\Sigma$ 可逆，设 $\Omega = \Sigma^{-1} = (\omega^{ij})$，则
$$\rho_{ij \cdot \text{others}} = -\frac{\omega^{ij}}{\sqrt{\omega^{ii} \omega^{jj}}}$$

**证明思路**：

从条件分布的角度出发。若 $X \sim N_p(\mu, \Sigma)$，给定其他变量 $X_{-\{i,j\}}$ 时，$(X_i, X_j)$ 的条件联合分布为二元正态。

利用多元正态的条件分布公式，可以证明条件方差与精度矩阵的对角元相关：
$$\operatorname{Var}(X_i \mid X_{-\{i\}}) = \frac{1}{\omega^{ii}}$$
$$\operatorname{Var}(X_j \mid X_{-\{j\}}) = \frac{1}{\omega^{jj}}$$
$$\operatorname{Cov}(X_i, X_j \mid X_{-\{i,j\}}) = -\frac{\omega^{ij}}{\omega^{ii}\omega^{jj}}$$

因此
$$\rho_{ij \cdot \text{others}} = \frac{\operatorname{Cov}(X_i, X_j \mid X_{-\{i,j\}})}{\sqrt{\operatorname{Var}(X_i \mid X_{-\{i\}})\operatorname{Var}(X_j \mid X_{-\{j\}})}} = -\frac{\omega^{ij}}{\sqrt{\omega^{ii}\omega^{jj}}}$$

#### 2.4.4 性质与应用

**性质**：
1. $\rho_{ij \cdot \text{others}} \in [-1, 1]$；
2. $\rho_{ij \cdot \text{others}} = 0$ 当且仅当 $\omega^{ij} = 0$，即 $X_i$ 与 $X_j$ 在给定其他变量条件下独立；
3. 偏相关系数通常比简单相关系数的绝对值小（因为排除了间接关联）。

**应用实例**：
- **多元回归中的共线性诊断**：如果某两个预测变量的偏相关系数接近 0，可能表明它们在给定其他变量后提供的信息重复；
- **因果关系推断**：在控制混淆因素后，偏相关系数可用于估计两变量间的"直接"关联强度；
- **图模型（Graphical Models）**：在高维统计中，偏相关系数为零结构用于推断条件独立性，构建精疏图模型。

**与简单相关的对比**：
- 简单相关系数 $r_{ij}$ 度量 $X_i, X_j$ 的总体线性关联（包括通过其他变量的间接关联）；
- 偏相关系数 $\rho_{ij \cdot \text{others}}$ 度量 $X_i, X_j$ 的直接线性关联（排除其他变量的作用）。

---

## 2.5 矩阵多元正态分布

#### 2.5.1 定义与基本概念

在实际应用中，常需要处理矩阵形式的随机数据。例如，多个观测对象的多个变量数据可以组织为矩阵。

**定义**：设 $X$ 是 $p \times q$ 的随机矩阵，其元素 $X_{ij}$ 为随机变量。如果可以表示为
$$X = M + AZB^T$$
其中 $Z$ 是 $p \times q$ 的矩阵，其所有元素为独立标准正态随机变量，$M$ 是常数矩阵，$A$ 是 $p \times p$ 矩阵，$B$ 是 $q \times q$ 矩阵，则称 $X$ 服从**矩阵多元正态分布**，记为 $X \sim M_p^q(M, A A^T, B B^T)$ 或 $X \sim N_{p,q}(M, \Sigma_r, \Sigma_c)$。

其中：
- $M$ 是均值矩阵；
- $\Sigma_r = AA^T$ 是行协方差矩阵（$p \times p$），度量矩阵不同行之间的关系；
- $\Sigma_c = BB^T$ 是列协方差矩阵（$q \times q$），度量矩阵不同列之间的关系。

#### 2.5.2 密度函数与性质

当 $\Sigma_r, \Sigma_c$ 都可逆时，$X$ 的概率密度函数为
$$f(X) = (2\pi)^{-pq/2} |\Sigma_r|^{-q/2} |\Sigma_c|^{-p/2} \exp\left\{-\frac{1}{2}\operatorname{tr}(\Sigma_r^{-1}(X-M)\Sigma_c^{-1}(X-M)^T)\right\}$$

**主要性质**：

1. **向量化关系**：若 $X \sim M_p^q(M, \Sigma_r, \Sigma_c)$，则
   $$\text{vec}(X) \sim N_{pq}(\text{vec}(M), \Sigma_c \otimes \Sigma_r)$$
   这将矩阵分布转化为向量形式。

2. **线性变换不变性**：若 $X \sim M_p^q(M, \Sigma_r, \Sigma_c)$，$A$ 和 $B$ 为常数矩阵（维度相容），则
   $$AXB^T \sim M_p^q(AMB^T, A\Sigma_r A^T, B\Sigma_c B^T)$$

3. **边际分布**：矩阵多元正态的任何行、列或子矩阵的边际分布仍是矩阵多元正态（或向量多元正态的特例）。

4. **条件分布**：给定某些行或列后，剩余部分的条件分布仍为矩阵多元正态。

#### 2.5.3 与 Wishart 分布的联系

**Wishart 分布的定义**：若 $X_{n \times p} \sim M_n^p(0, I_n, \Sigma)$（$n$ 个独立多元正态观测），则
$$S = X^T X \sim W_p(n, \Sigma)$$
称为 Wishart 分布，参数为自由度 $n$ 和尺度矩阵 $\Sigma$。

**密度函数**（当 $S$ 为 $p \times p$ 正定矩阵时）：
$$f(S) = \frac{1}{2^{np/2}\Gamma_p(n/2)|\Sigma|^{n/2}} |S|^{(n-p-1)/2} \exp\left\{-\frac{1}{2}\operatorname{tr}(\Sigma^{-1}S)\right\}$$

其中 $\Gamma_p(\cdot)$ 是多元 Gamma 函数：
$$\Gamma_p(a) = \pi^{p(p-1)/4} \prod_{j=0}^{p-1} \Gamma\left(a - \frac{j}{2}\right)$$

**性质**：
- $E[S] = n\Sigma$；
- 若 $S_1 \sim W_p(n_1, \Sigma)$，$S_2 \sim W_p(n_2, \Sigma)$ 独立，则 $S_1 + S_2 \sim W_p(n_1 + n_2, \Sigma)$（可加性）；
- Wishart 分布是样本协方差矩阵的抽样分布，是多元统计推断的基础。

#### 2.5.4 Hotelling T² 分布

**定义与背景**：

Hotelling T² 分布是多元 t 分布的推广。设 $\bar{X}$ 是从 $N_p(\mu, \Sigma)$ 中抽取的 $n$ 个样本的均值，$S$ 是样本协方差矩阵，定义
$$T^2 = n(\bar{X} - \mu)^T S^{-1} (\bar{X} - \mu)$$

则 $T^2$ 服从 **Hotelling T² 分布**，记为 $T^2 \sim T^2(p, n-1)$。

**关键结论**：

与 F 分布的关系：
$$\frac{n - p}{(n-1)p} T^2 \sim F_{p, n-p}$$

这个关系在多元假设检验中至关重要，用于构造关于均值向量的检验统计量。

**应用**：
- 多元均值的单样本假设检验；
- 两样本多元均值的比较（Hotelling T² 检验）；
- 多元方差分析（MANOVA）的基础。

---

## 学习目标
- [ ] 理解随机向量的期望、协方差与相关矩阵
- [ ] 掌握多元正态分布的三种等价定义
- [ ] 理解多元正态的性质（线性组合、可加性、二次型分布、边际与条件分布）
- [ ] 掌握多元正态中不相关与独立的等价性
- [ ] 理解和计算偏相关系数及其几何意义
- [ ] 掌握矩阵多元正态分布与向量形式的转换
- [ ] 了解 Wishart 分布与 Hotelling T² 分布的定义与性质
- [ ] 能够应用矩阵分布进行多元统计推断

## 参考资源
- Anderson, T.W. (2003). An Introduction to Multivariate Statistical Analysis (3rd ed.).
- Muirhead, R.J. (1982). Aspects of Multivariate Statistical Theory.
- Johnson, R.A., & Wichern, D.W. (2007). Applied Multivariate Statistical Analysis.



