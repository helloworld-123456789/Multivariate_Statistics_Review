# 第一章：高等代数的基本知识

## 概述
本章介绍多元统计分析中需要的矩阵代数基础知识。大部分高等代数知识都比较基础，本章对基础知识只做简要介绍，重点内容将根据后续指令逐步展开详细讲解。

## 主要内容

### 1.1 矩阵基本概念与运算 ⚡ 基础概述
- 矩阵的定义与表示
- 矩阵的加减法、数量乘法
- 矩阵的乘法
- 矩阵的转置与对称矩阵

### 1.2 矩阵的行列式与逆矩阵 ⚡ 基础概述
- 行列式的定义与性质
- 矩阵可逆的条件
- 逆矩阵的求法
- 分块矩阵的逆

### 1.3 特征值与特征向量 ⚡ 基础概述
- 特征多项式
- 特征值与特征向量的定义
- 特征向量的正交性
- 相似矩阵与合同矩阵

### 1.4 Kronecker乘积 📌 重点内容

#### 1.4.1 定义

设 $A$ 为 $m \times n$ 矩阵，$B$ 为 $p \times q$ 矩阵，则 $A$ 与 $B$ 的**Kronecker乘积**（也称直积或张量积）定义为：

$$A \otimes B = \begin{pmatrix}
a_{11}B & a_{12}B & \cdots & a_{1n}B \\
a_{21}B & a_{22}B & \cdots & a_{2n}B \\
\vdots & \vdots & \ddots & \vdots \\
a_{m1}B & a_{m2}B & \cdots & a_{mn}B
\end{pmatrix}$$

结果是一个 $mp \times nq$ 的矩阵。

#### 1.4.2 性质

1. **结合律**：$(A \otimes B) \otimes C = A \otimes (B \otimes C)$
   
   **例**：设 $A = \begin{pmatrix} 1 \end{pmatrix}$，$B = \begin{pmatrix} 2 \end{pmatrix}$，$C = \begin{pmatrix} 3 \end{pmatrix}$
   
   则 $(A \otimes B) \otimes C = (1 \cdot 2) \otimes 3 = 2 \otimes 3 = 6$
   
   而 $A \otimes (B \otimes C) = 1 \otimes (2 \cdot 3) = 1 \otimes 6 = 6$ ✓

2. **分配律**：
   - $(A + B) \otimes C = A \otimes C + B \otimes C$（当 $A, B$ 同阶）
   - $A \otimes (B + C) = A \otimes B + A \otimes C$（当 $B, C$ 同阶）
   
   **例**：设 $A = \begin{pmatrix} 1 \\ 2 \end{pmatrix}$，$B = \begin{pmatrix} 3 \\ 4 \end{pmatrix}$，$C = \begin{pmatrix} 1 & 2 \end{pmatrix}$
   
   则 $(A + B) \otimes C = \begin{pmatrix} 4 \\ 6 \end{pmatrix} \otimes \begin{pmatrix} 1 & 2 \end{pmatrix} = \begin{pmatrix} 4 & 8 \\ 6 & 12 \end{pmatrix}$
   
   而 $A \otimes C + B \otimes C = \begin{pmatrix} 1 & 2 \\ 2 & 4 \end{pmatrix} + \begin{pmatrix} 3 & 6 \\ 4 & 8 \end{pmatrix} = \begin{pmatrix} 4 & 8 \\ 6 & 12 \end{pmatrix}$ ✓

3. **标量倍数**：
   - $(kA) \otimes B = k(A \otimes B) = A \otimes (kB)$，其中 $k$ 为标量
   
   **例**：设 $A = \begin{pmatrix} 1 & 2 \end{pmatrix}$，$B = \begin{pmatrix} 1 \\ 2 \end{pmatrix}$，$k = 2$
   
   则 $(2A) \otimes B = \begin{pmatrix} 2 & 4 \end{pmatrix} \otimes \begin{pmatrix} 1 \\ 2 \end{pmatrix} = \begin{pmatrix} 2 & 4 \\ 4 & 8 \end{pmatrix}$
   
   而 $2(A \otimes B) = 2 \begin{pmatrix} 1 & 2 \\ 2 & 4 \end{pmatrix} = \begin{pmatrix} 2 & 4 \\ 4 & 8 \end{pmatrix}$ ✓

4. **转置**：
   - $(A \otimes B)^T = A^T \otimes B^T$
   
   **例**：设 $A = \begin{pmatrix} 1 & 2 \end{pmatrix}$，$B = \begin{pmatrix} 3 & 4 \\ 5 & 6 \end{pmatrix}$
   
   则 $A \otimes B = \begin{pmatrix} 3 & 4 & 6 & 8 \\ 5 & 6 & 10 & 12 \end{pmatrix}$
   
   $(A \otimes B)^T = \begin{pmatrix} 3 & 5 \\ 4 & 6 \\ 6 & 10 \\ 8 & 12 \end{pmatrix}$
   
   而 $A^T \otimes B^T = \begin{pmatrix} 1 \\ 2 \end{pmatrix} \otimes \begin{pmatrix} 3 & 5 \\ 4 & 6 \end{pmatrix} = \begin{pmatrix} 3 & 5 \\ 4 & 6 \\ 6 & 10 \\ 8 & 12 \end{pmatrix}$ ✓

5. **乘积性质**：设 $A$ 为 $m \times n$ 矩阵，$B$ 为 $n \times p$ 矩阵，$C$ 为 $q \times r$ 矩阵，$D$ 为 $r \times s$ 矩阵，则：
   - $(A \otimes C)(B \otimes D) = (AB) \otimes (CD)$
   
   **例**：设 $A = \begin{pmatrix} 1 & 0 \\ 0 & 2 \end{pmatrix}$，$B = \begin{pmatrix} 1 & 1 \\ 1 & 1 \end{pmatrix}$，$C = \begin{pmatrix} 1 \\ 0 \end{pmatrix}$，$D = \begin{pmatrix} 1 & 0 \end{pmatrix}$
   
   则 $AB = \begin{pmatrix} 1 & 1 \\ 2 & 2 \end{pmatrix}$，$CD = \begin{pmatrix} 1 & 0 \\ 0 & 0 \end{pmatrix}$
   
   $(AB) \otimes (CD) = \begin{pmatrix} 1 & 0 & 1 & 0 \\ 0 & 0 & 0 & 0 \\ 2 & 0 & 2 & 0 \\ 0 & 0 & 0 & 0 \end{pmatrix}$
   
   而 $(A \otimes C)(B \otimes D) = \begin{pmatrix} 1 & 1 & 0 & 0 \\ 1 & 1 & 0 & 0 \\ 0 & 0 & 2 & 2 \\ 0 & 0 & 2 & 2 \end{pmatrix} \begin{pmatrix} 1 & 0 & 1 & 0 \\ 1 & 0 & 1 & 0 \\ 0 & 0 & 0 & 0 \\ 0 & 0 & 0 & 0 \end{pmatrix} = \begin{pmatrix} 1 & 0 & 1 & 0 \\ 0 & 0 & 0 & 0 \\ 2 & 0 & 2 & 0 \\ 0 & 0 & 0 & 0 \end{pmatrix}$ ✓

6. **迹的性质**：
   - $\text{tr}(A \otimes B) = \text{tr}(A) \cdot \text{tr}(B)$
   
   **例**：设 $A = \begin{pmatrix} 1 & 0 \\ 0 & 2 \end{pmatrix}$，$B = \begin{pmatrix} 1 & 1 \\ 1 & 1 \end{pmatrix}$
   
   则 $\text{tr}(A) = 3$，$\text{tr}(B) = 2$
   
   $A \otimes B = \begin{pmatrix} 1 & 1 & 0 & 0 \\ 1 & 1 & 0 & 0 \\ 0 & 0 & 2 & 2 \\ 0 & 0 & 2 & 2 \end{pmatrix}$
   
   $\text{tr}(A \otimes B) = 1 + 1 + 2 + 2 = 6 = 3 \times 2$ ✓

7. **行列式的性质**：设 $A$ 为 $m \times m$ 矩阵，$B$ 为 $n \times n$ 矩阵，则：
   - $|A \otimes B| = |A|^n |B|^m$
   
   **例**：设 $A = \begin{pmatrix} 2 & 0 \\ 0 & 3 \end{pmatrix}$（$2 \times 2$），$B = \begin{pmatrix} 1 & 1 \\ 0 & 2 \end{pmatrix}$（$2 \times 2$）
   
   则 $|A| = 6$，$|B| = 2$，$|A|^2 = 36$，$|B|^2 = 4$
   
   $|A \otimes B| = 36 \times 4 = 144$（由性质）✓

8. **秩的性质**：
   - $\text{rank}(A \otimes B) = \text{rank}(A) \cdot \text{rank}(B)$
   
   **例**：设 $A = \begin{pmatrix} 1 & 0 \\ 0 & 0 \end{pmatrix}$（秩为1），$B = \begin{pmatrix} 1 & 1 \\ 1 & 1 \end{pmatrix}$（秩为1）
   
   则 $\text{rank}(A \otimes B) = 1 \times 1 = 1$
   
   $A \otimes B = \begin{pmatrix} 1 & 1 & 0 & 0 \\ 1 & 1 & 0 & 0 \\ 0 & 0 & 0 & 0 \\ 0 & 0 & 0 & 0 \end{pmatrix}$（显然秩为1）✓

9. **特征值与特征向量**：设 $\lambda_i$ 是 $A$ 的特征值，对应的特征向量为 $x_i$；$\mu_j$ 是 $B$ 的特征值，对应的特征向量为 $y_j$，则 $\lambda_i \mu_j$ 是 $A \otimes B$ 的特征值，对应的特征向量为 $x_i \otimes y_j$。
   
   **例**：设 $A = \begin{pmatrix} 2 & 0 \\ 0 & 3 \end{pmatrix}$，$B = \begin{pmatrix} 1 & 0 \\ 0 & 2 \end{pmatrix}$
   
   $A$ 的特征值为 2, 3，对应特征向量为 $\begin{pmatrix} 1 \\ 0 \end{pmatrix}$，$\begin{pmatrix} 0 \\ 1 \end{pmatrix}$
   
   $B$ 的特征值为 1, 2，对应特征向量为 $\begin{pmatrix} 1 \\ 0 \end{pmatrix}$，$\begin{pmatrix} 0 \\ 1 \end{pmatrix}$
   
   则 $A \otimes B$ 的特征值为 $2 \times 1 = 2$，$2 \times 2 = 4$，$3 \times 1 = 3$，$3 \times 2 = 6$ ✓

10. **逆矩阵**：
    - $(A \otimes B)^{-1} = A^{-1} \otimes B^{-1}$（当 $A, B$ 可逆时）
    
    **例**：设 $A = \begin{pmatrix} 2 & 0 \\ 0 & 1 \end{pmatrix}$，$B = \begin{pmatrix} 2 & 0 \\ 0 & 2 \end{pmatrix}$
    
    则 $A^{-1} = \begin{pmatrix} 1/2 & 0 \\ 0 & 1 \end{pmatrix}$，$B^{-1} = \begin{pmatrix} 1/2 & 0 \\ 0 & 1/2 \end{pmatrix}$
    
    $A^{-1} \otimes B^{-1} = \begin{pmatrix} 1/4 & 0 & 0 & 0 \\ 0 & 1/4 & 0 & 0 \\ 0 & 0 & 1/2 & 0 \\ 0 & 0 & 0 & 1/2 \end{pmatrix}$
    
    验证可得 $(A \otimes B)^{-1} = A^{-1} \otimes B^{-1}$ ✓


### 1.5 拉直运算（向量化） 📌 重点内容

#### 1.5.1 定义

将矩阵 $A = (a_{ij})$ 的所有列按列向量依次排成一个列向量，称为矩阵 $A$ 的**拉直向量**或**向量化**，记为 $\text{vec}(A)$ 或 $\text{vech}(A)$。

设 $A$ 为 $m \times n$ 矩阵，则：

$$\text{vec}(A) = \begin{pmatrix}
a_{1:} \\
a_{2:} \\
\vdots \\
a_{n:}
\end{pmatrix} \in \mathbb{R}^{mn \times 1}$$

其中 $a_{j:}$ 是 $A$ 的第 $j$ 列。

**例**：设 $A = \begin{pmatrix} 1 & 2 \\ 3 & 4 \\ 5 & 6 \end{pmatrix}$，则 $\text{vec}(A) = \begin{pmatrix} 1 \\ 3 \\ 5 \\ 2 \\ 4 \\ 6 \end{pmatrix}$

#### 1.5.2 性质

1. **线性性**：
   - $\text{vec}(A + B) = \text{vec}(A) + \text{vec}(B)$
   - $\text{vec}(kA) = k\cdot\text{vec}(A)$
   
   **例**：设 $A = \begin{pmatrix} 1 & 2 \\ 3 & 4 \end{pmatrix}$，$B = \begin{pmatrix} 1 & 1 \\ 1 & 1 \end{pmatrix}$，$k = 2$
   
   则 $\text{vec}(A) = \begin{pmatrix} 1 \\ 3 \\ 2 \\ 4 \end{pmatrix}$，$\text{vec}(B) = \begin{pmatrix} 1 \\ 1 \\ 1 \\ 1 \end{pmatrix}$
   
   $\text{vec}(A + B) = \begin{pmatrix} 2 \\ 4 \\ 3 \\ 5 \end{pmatrix} = \begin{pmatrix} 1 \\ 3 \\ 2 \\ 4 \end{pmatrix} + \begin{pmatrix} 1 \\ 1 \\ 1 \\ 1 \end{pmatrix}$ ✓
   
   $\text{vec}(2A) = \begin{pmatrix} 2 \\ 6 \\ 4 \\ 8 \end{pmatrix} = 2 \begin{pmatrix} 1 \\ 3 \\ 2 \\ 4 \end{pmatrix}$ ✓

2. **转置的拉直**：
   - $\text{vec}(A^T) = K_{n,m} \text{vec}(A)$，其中 $K_{n,m}$ 是换位矩阵（commutation matrix）
   
   **例**：设 $A = \begin{pmatrix} 1 & 2 \\ 3 & 4 \\ 5 & 6 \end{pmatrix}$（$3 \times 2$）
   
   则 $\text{vec}(A) = \begin{pmatrix} 1 \\ 3 \\ 5 \\ 2 \\ 4 \\ 6 \end{pmatrix}$
   
   $A^T = \begin{pmatrix} 1 & 3 & 5 \\ 2 & 4 & 6 \end{pmatrix}$，$\text{vec}(A^T) = \begin{pmatrix} 1 \\ 2 \\ 3 \\ 4 \\ 5 \\ 6 \end{pmatrix}$
   
   换位矩阵 $K_{2,3}$ 将列向量化为行向量化的顺序 ✓

3. **矩阵乘积的拉直** ⭐ 重要性质：
   设 $A$ 为 $m \times n$ 矩阵，$B$ 为 $n \times p$ 矩阵，$C$ 为 $p \times q$ 矩阵，则：
   
   $$\text{vec}(ABC) = (C^T \otimes A)\text{vec}(B)$$
   
   特别地：
   - $\text{vec}(AB) = (B^T \otimes I_m)\text{vec}(A) = (I_p \otimes A)\text{vec}(B)$
   - $\text{vec}(AXB) = (B^T \otimes A)\text{vec}(X)$
   
   **例**：设 $A = \begin{pmatrix} 1 & 0 \\ 0 & 2 \end{pmatrix}$，$X = \begin{pmatrix} 1 & 1 \\ 1 & 1 \end{pmatrix}$，$B = \begin{pmatrix} 1 \\ 2 \end{pmatrix}$
   
   则 $AX = \begin{pmatrix} 1 & 1 \\ 2 & 2 \end{pmatrix}$，$AXB = \begin{pmatrix} 2 \\ 6 \end{pmatrix}$
   
   $\text{vec}(AXB) = \begin{pmatrix} 2 \\ 6 \end{pmatrix}$
   
   $B^T \otimes A = \begin{pmatrix} 1 & 0 \\ 0 & 2 \\ 2 & 0 \\ 0 & 4 \end{pmatrix}$，$\text{vec}(X) = \begin{pmatrix} 1 \\ 1 \\ 1 \\ 1 \end{pmatrix}$
   
   $(B^T \otimes A)\text{vec}(X) = \begin{pmatrix} 2 \\ 6 \end{pmatrix}$ ✓

4. **迹与拉直**：
   $$\text{tr}(A^T B) = [\text{vec}(A)]^T \text{vec}(B)$$
   
   **例**：设 $A = \begin{pmatrix} 1 & 2 \\ 3 & 4 \end{pmatrix}$，$B = \begin{pmatrix} 1 & 1 \\ 1 & 1 \end{pmatrix}$
   
   则 $A^T = \begin{pmatrix} 1 & 3 \\ 2 & 4 \end{pmatrix}$，$A^T B = \begin{pmatrix} 4 & 4 \\ 6 & 6 \end{pmatrix}$
   
   $\text{tr}(A^T B) = 4 + 6 = 10$
   
   $\text{vec}(A) = \begin{pmatrix} 1 \\ 3 \\ 2 \\ 4 \end{pmatrix}$，$\text{vec}(B) = \begin{pmatrix} 1 \\ 1 \\ 1 \\ 1 \end{pmatrix}$
   
   $[\text{vec}(A)]^T \text{vec}(B) = (1 + 3 + 2 + 4) = 10$ ✓

5. **Kronecker乘积与拉直的关系**：
   $$\text{vec}(AXB) = (B^T \otimes A)\text{vec}(X)$$
   
   （已在性质3中给出）

6. **期望与拉直**：
   $$E[\text{vec}(X)] = \text{vec}(E[X])$$
   
   **例**：设随机矩阵 $X$ 的期望为 $E[X] = \begin{pmatrix} 1 & 2 \\ 3 & 4 \end{pmatrix}$
   
   则 $E[\text{vec}(X)] = E\begin{pmatrix} X_{11} \\ X_{21} \\ X_{12} \\ X_{22} \end{pmatrix} = \begin{pmatrix} E[X_{11}] \\ E[X_{21}] \\ E[X_{12}] \\ E[X_{22}] \end{pmatrix} = \begin{pmatrix} 1 \\ 3 \\ 2 \\ 4 \end{pmatrix}$
   
   $\text{vec}(E[X]) = \begin{pmatrix} 1 \\ 3 \\ 2 \\ 4 \end{pmatrix}$ ✓

7. **方差与拉直**（对称矩阵）：
   对于随机矩阵 $X$，有
   $$\text{Cov}(\text{vec}(X)) = E[\text{vec}(X-E[X])\text{vec}^T(X-E[X])]$$
   
   **例**：设随机矩阵 $X$ 有 $E[X] = \mu = \begin{pmatrix} 0 \\ 0 \end{pmatrix}$，$\text{Cov}(X_{ij})$ 为已知
   
   则 $\text{Cov}(\text{vec}(X)) = E[\text{vec}(X)\text{vec}^T(X)]$ 是 $X$ 各元素的方差-协方差矩阵 ✓


### 1.6 矩阵分解 📌 重点内容

#### 1.6.1 三角分解（LU分解）

##### 定义

设 $A$ 是 $n \times n$ 非奇异矩阵，如果 $A$ 可以分解为
$$A = LU$$
其中 $L$ 是下三角矩阵（主对角线元素为1），$U$ 是上三角矩阵，则称此分解为 $A$ 的**三角分解**或**LU分解**。

##### 性质

1. **唯一性**：若 $A$ 的所有顺序主子式都不为零，则LU分解存在且唯一。

2. **行列式**：$|A| = |L| \cdot |U| = 1 \cdot u_{11}u_{22}\cdots u_{nn} = u_{11}u_{22}\cdots u_{nn}$

3. **秩**：$\text{rank}(A) = \text{rank}(L) + \text{rank}(U) - n$

##### 证明要点

对于非奇异矩阵 $A$，通过高斯消元法可以构造出LU分解。设 $A = (a_{ij})$，按如下方式构造：
- 第一步消去 $A$ 的第一列下面的元素
- 第二步消去后续列的下面元素
- 重复直到得到上三角矩阵 $U$，记录消元乘数得到 $L$

##### 应用实例

**例**：求矩阵 $A = \begin{pmatrix} 2 & 2 & 3 \\ 4 & 7 & 7 \\ -2 & 4 & 5 \end{pmatrix}$ 的LU分解

**解**：
- $R_2 - 2R_1$：$\begin{pmatrix} 2 & 2 & 3 \\ 0 & 3 & 1 \\ -2 & 4 & 5 \end{pmatrix}$
- $R_3 + R_1$：$\begin{pmatrix} 2 & 2 & 3 \\ 0 & 3 & 1 \\ 0 & 6 & 8 \end{pmatrix}$
- $R_3 - 2R_2$：$\begin{pmatrix} 2 & 2 & 3 \\ 0 & 3 & 1 \\ 0 & 0 & 6 \end{pmatrix} = U$

因此 $L = \begin{pmatrix} 1 & 0 & 0 \\ 2 & 1 & 0 \\ -1 & 2 & 1 \end{pmatrix}$

验证：$LU = \begin{pmatrix} 1 & 0 & 0 \\ 2 & 1 & 0 \\ -1 & 2 & 1 \end{pmatrix} \begin{pmatrix} 2 & 2 & 3 \\ 0 & 3 & 1 \\ 0 & 0 & 6 \end{pmatrix} = \begin{pmatrix} 2 & 2 & 3 \\ 4 & 7 & 7 \\ -2 & 4 & 5 \end{pmatrix} = A$ ✓

#### 1.6.2 Cholesky分解

##### 定义

设 $A$ 是 $n \times n$ 正定矩阵，则存在唯一的下三角矩阵 $L$，其对角线元素都是正数，使得
$$A = LL^T$$
此分解称为 $A$ 的**Cholesky分解**。

也可以写成 $A = GG^T$，其中 $G$ 是上三角矩阵。

##### 性质

1. **存在性与唯一性**：对任何正定矩阵 $A$，Cholesky分解存在且唯一。

2. **行列式**：
$$|A| = (l_{11}l_{22}\cdots l_{nn})^2$$

3. **秩**：$\text{rank}(A) = \text{rank}(L) = n$（因为 $A$ 正定）

4. **数值稳定性**：Cholesky分解比LU分解数值稳定性更好。

##### 证明

对 $n$ 进行数学归纳法。设 $A = \begin{pmatrix} a_{11} & \mathbf{a}^T \\ \mathbf{a} & A_1 \end{pmatrix}$，其中 $A_1$ 是 $(n-1) \times (n-1)$ 矩阵。

设 $L = \begin{pmatrix} l_{11} & \mathbf{0}^T \\ \mathbf{l} & L_1 \end{pmatrix}$，则
$$A = LL^T = \begin{pmatrix} l_{11}^2 & l_{11}\mathbf{l}^T \\ l_{11}\mathbf{l} & \mathbf{l}\mathbf{l}^T + L_1L_1^T \end{pmatrix}$$

比较元素得：
- $l_{11} = \sqrt{a_{11}}$
- $\mathbf{l} = \frac{1}{l_{11}}\mathbf{a}$
- $L_1L_1^T = A_1 - \mathbf{l}\mathbf{l}^T$

对 $A_1 - \mathbf{l}\mathbf{l}^T$ 使用归纳假设即得 $L_1$。

##### 应用实例

**例**：求矩阵 $A = \begin{pmatrix} 4 & 2 & 2 \\ 2 & 3 & 1 \\ 2 & 1 & 3 \end{pmatrix}$ 的Cholesky分解

**解**：
设 $L = \begin{pmatrix} l_{11} & 0 & 0 \\ l_{21} & l_{22} & 0 \\ l_{31} & l_{32} & l_{33} \end{pmatrix}$

由 $A = LL^T$：
- $l_{11}^2 = 4 \Rightarrow l_{11} = 2$
- $l_{21} \cdot 2 = 2 \Rightarrow l_{21} = 1$
- $l_{31} \cdot 2 = 2 \Rightarrow l_{31} = 1$
- $l_{21}^2 + l_{22}^2 = 3 \Rightarrow 1 + l_{22}^2 = 3 \Rightarrow l_{22} = \sqrt{2}$
- $l_{21}l_{31} + l_{22}l_{32} = 1 \Rightarrow 1 + \sqrt{2}l_{32} = 1 \Rightarrow l_{32} = 0$
- $l_{31}^2 + l_{32}^2 + l_{33}^2 = 3 \Rightarrow 1 + 0 + l_{33}^2 = 3 \Rightarrow l_{33} = \sqrt{2}$

因此 $L = \begin{pmatrix} 2 & 0 & 0 \\ 1 & \sqrt{2} & 0 \\ 1 & 0 & \sqrt{2} \end{pmatrix}$

验证：$LL^T = \begin{pmatrix} 4 & 2 & 2 \\ 2 & 3 & 1 \\ 2 & 1 & 3 \end{pmatrix}$ ✓

**应用**：
- 求解线性方程组 $Ax = b$：先求 $L$，再解 $Ly = b$ 和 $L^Tx = y$
- 计算行列式：$|A| = (l_{11}l_{22}\cdots l_{nn})^2$
- 在多元正态分布中生成随机向量

#### 1.6.3 谱分解（特征值分解）

##### 定义

设 $A$ 是 $n \times n$ 对称矩阵，$\lambda_1, \lambda_2, \ldots, \lambda_n$ 是其特征值（包括重数），对应的标准正交特征向量为 $\mathbf{e}_1, \mathbf{e}_2, \ldots, \mathbf{e}_n$，则
$$A = P\Lambda P^T$$
其中 $P = (\mathbf{e}_1, \mathbf{e}_2, \ldots, \mathbf{e}_n)$ 是正交矩阵，$\Lambda = \text{diag}(\lambda_1, \lambda_2, \ldots, \lambda_n)$ 是对角矩阵。

也可以写成：
$$A = \sum_{i=1}^{n} \lambda_i \mathbf{e}_i \mathbf{e}_i^T$$
称为 $A$ 的**谱分解**。

##### 性质

1. **对称性保证**：对于对称矩阵，所有特征值都是实数。

2. **正交性**：特征向量可以选为两两正交的。

3. **二次型**：对于任意向量 $\mathbf{x}$，
$$\mathbf{x}^T A \mathbf{x} = \sum_{i=1}^{n} \lambda_i (y_i)^2$$
其中 $\mathbf{y} = P^T\mathbf{x}$，$(y_i)$ 是坐标。

4. **平方根矩阵**：若 $A$ 是正定矩阵，则
$$A^{1/2} = P\Lambda^{1/2}P^T = \sum_{i=1}^{n} \sqrt{\lambda_i} \mathbf{e}_i \mathbf{e}_i^T$$
满足 $(A^{1/2})^2 = A$

##### 证明

由对称矩阵的谱定理，存在正交矩阵 $P$ 使得 $A = P\Lambda P^T$。反之，若已知 $A$ 的特征值和特征向量，直接按定义计算即可。

关于性质4：$A^{1/2} = P\Lambda^{1/2}P^T$，则
$$(A^{1/2})^2 = P\Lambda^{1/2}P^T P\Lambda^{1/2}P^T = P\Lambda P^T = A$$

##### 应用实例

**例**：求矩阵 $A = \begin{pmatrix} 2 & 1 \\ 1 & 2 \end{pmatrix}$ 的谱分解

**解**：
特征方程：$\det(A - \lambda I) = (2-\lambda)^2 - 1 = \lambda^2 - 4\lambda + 3 = 0$

特征值：$\lambda_1 = 3$，$\lambda_2 = 1$

对于 $\lambda_1 = 3$：$(A - 3I)\mathbf{x} = 0 \Rightarrow \begin{pmatrix} -1 & 1 \\ 1 & -1 \end{pmatrix}\mathbf{x} = 0$
得特征向量 $\mathbf{v}_1 = \begin{pmatrix} 1 \\ 1 \end{pmatrix}$，标准化得 $\mathbf{e}_1 = \frac{1}{\sqrt{2}}\begin{pmatrix} 1 \\ 1 \end{pmatrix}$

对于 $\lambda_2 = 1$：$(A - I)\mathbf{x} = 0 \Rightarrow \begin{pmatrix} 1 & 1 \\ 1 & 1 \end{pmatrix}\mathbf{x} = 0$
得特征向量 $\mathbf{v}_2 = \begin{pmatrix} 1 \\ -1 \end{pmatrix}$，标准化得 $\mathbf{e}_2 = \frac{1}{\sqrt{2}}\begin{pmatrix} 1 \\ -1 \end{pmatrix}$

谱分解：
$$A = 3 \cdot \frac{1}{2}\begin{pmatrix} 1 \\ 1 \end{pmatrix}\begin{pmatrix} 1 & 1 \end{pmatrix} + 1 \cdot \frac{1}{2}\begin{pmatrix} 1 \\ -1 \end{pmatrix}\begin{pmatrix} 1 & -1 \end{pmatrix}$$

$$= \frac{3}{2}\begin{pmatrix} 1 & 1 \\ 1 & 1 \end{pmatrix} + \frac{1}{2}\begin{pmatrix} 1 & -1 \\ -1 & 1 \end{pmatrix} = \begin{pmatrix} 2 & 1 \\ 1 & 2 \end{pmatrix}$$

**应用**：
- 判定矩阵正定性：$A$ 正定 $\Leftrightarrow$ 所有特征值 $\lambda_i > 0$
- 计算矩阵的幂：$A^k = P\Lambda^k P^T$
- 多元统计中的协方差矩阵对角化
- 主成分分析（PCA）的基础

#### 1.6.4 奇异值分解（SVD）

##### 定义

设 $A$ 是 $m \times n$ 矩阵，秩为 $r \leq \min(m,n)$，则存在正交矩阵 $U$（$m \times m$）和 $V$（$n \times n$），使得
$$A = U\Sigma V^T$$
其中 $\Sigma$ 是 $m \times n$ 的对角矩阵，形式为
$$\Sigma = \begin{pmatrix} 
\sigma_1 & 0 & \cdots & 0 \\
0 & \sigma_2 & \cdots & 0 \\
\vdots & \vdots & \ddots & \vdots \\
0 & 0 & \cdots & \sigma_r \\
0 & 0 & \cdots & 0 \\
\vdots & \vdots & \ddots & \vdots
\end{pmatrix}$$
其中 $\sigma_1 \geq \sigma_2 \geq \cdots \geq \sigma_r > 0$ 称为**奇异值**，是 $AA^T$ 或 $A^TA$ 的非零特征值的平方根。

##### 性质

1. **奇异值的获得**：
   - $\sigma_i^2$ 是 $A^TA$ 的特征值
   - $\sigma_i^2$ 也是 $AA^T$ 的特征值
   - $\sigma_i = \sqrt{\lambda_i(A^TA)} = \sqrt{\lambda_i(AA^T)}$

2. **秩的关系**：$\text{rank}(A) = $ 非零奇异值的个数

3. **Frobenius范数**：
$$\|A\|_F^2 = \sum_{i=1}^{r} \sigma_i^2$$

4. **谱范数**：
$$\|A\|_2 = \sigma_1$$

5. **广义逆矩阵**：
$$A^+ = V\Sigma^+ U^T$$
其中 $\Sigma^+$ 是 $\Sigma$ 的广义逆（将非零奇异值取倒数）。

##### 证明要点

考虑 $A^TA$（一个 $n \times n$ 对称矩阵），设其特征值为 $\lambda_1 \geq \lambda_2 \geq \cdots \geq \lambda_n \geq 0$，对应的标准正交特征向量为 $\mathbf{v}_1, \ldots, \mathbf{v}_n$。

令 $\sigma_i = \sqrt{\lambda_i}$（$i = 1, \ldots, r$），$\mathbf{u}_i = \frac{1}{\sigma_i}A\mathbf{v}_i$（对于 $\sigma_i \neq 0$）。

可以验证 $\mathbf{u}_1, \ldots, \mathbf{u}_r$ 是两两正交的单位向量，扩充为 $\mathbb{R}^m$ 的标准正交基得到 $\mathbf{u}_1, \ldots, \mathbf{u}_m$。

设 $U = (\mathbf{u}_1, \ldots, \mathbf{u}_m)$，$V = (\mathbf{v}_1, \ldots, \mathbf{v}_n)$，则 $A = U\Sigma V^T$。

##### 应用实例

**例**：求矩阵 $A = \begin{pmatrix} 1 & 0 \\ 0 & 1 \\ 0 & 0 \end{pmatrix}$ 的SVD分解

**解**：
$A^TA = \begin{pmatrix} 1 & 0 \\ 0 & 1 \end{pmatrix}$

特征值为 $\lambda_1 = 1$，$\lambda_2 = 1$，对应特征向量为 $\mathbf{v}_1 = \begin{pmatrix} 1 \\ 0 \end{pmatrix}$，$\mathbf{v}_2 = \begin{pmatrix} 0 \\ 1 \end{pmatrix}$

$\sigma_1 = \sigma_2 = 1$

$\mathbf{u}_1 = \frac{1}{1}A\mathbf{v}_1 = \frac{1}{1}\begin{pmatrix} 1 \\ 0 \\ 0 \end{pmatrix} = \begin{pmatrix} 1 \\ 0 \\ 0 \end{pmatrix}$

$\mathbf{u}_2 = \frac{1}{1}A\mathbf{v}_2 = \frac{1}{1}\begin{pmatrix} 0 \\ 1 \\ 0 \end{pmatrix} = \begin{pmatrix} 0 \\ 1 \\ 0 \end{pmatrix}$

补充 $\mathbf{u}_3 = \begin{pmatrix} 0 \\ 0 \\ 1 \end{pmatrix}$

因此 $U = \begin{pmatrix} 1 & 0 & 0 \\ 0 & 1 & 0 \\ 0 & 0 & 1 \end{pmatrix}$，$V = \begin{pmatrix} 1 & 0 \\ 0 & 1 \end{pmatrix}$，$\Sigma = \begin{pmatrix} 1 & 0 \\ 0 & 1 \\ 0 & 0 \end{pmatrix}$

验证：$U\Sigma V^T = A$ ✓

**复杂例子**：$A = \begin{pmatrix} 1 & 1 \\ 0 & 1 \\ 0 & 0 \end{pmatrix}$

$A^TA = \begin{pmatrix} 1 & 1 \\ 1 & 2 \end{pmatrix}$，特征多项式：$\det(\begin{pmatrix} 1-\lambda & 1 \\ 1 & 2-\lambda \end{pmatrix}) = \lambda^2 - 3\lambda + 1 = 0$

$\lambda_1 = \frac{3 + \sqrt{5}}{2} \approx 2.618$，$\lambda_2 = \frac{3 - \sqrt{5}}{2} \approx 0.382$

$\sigma_1 = \sqrt{2.618} \approx 1.618$，$\sigma_2 = \sqrt{0.382} \approx 0.618$

（具体计算省略，实际应用中通常用数值方法计算）

**应用**：
- 矩阵秩的确定与低秩近似
- 图像压缩与处理
- 推荐系统（协同过滤）
- 多元统计中的降维方法
- 计算矩阵的广义逆

### 1.7 矩阵与向量的微商 📌 重点内容

#### 1.7.1 记号约定
- 向量均为列向量；$\nabla_x f = \frac{\partial f}{\partial x}$；$\frac{\partial f}{\partial X}$ 按元素排列为与 $X$ 同型的矩阵。
- 若 $A$ 对称，可用 $\operatorname{sym}(A) = \tfrac{1}{2}(A + A^T)$ 简化写法。

#### 1.7.2 基本规则（常用结论）
- $\dfrac{\partial}{\partial x}(a^T x) = a$；$\dfrac{\partial}{\partial x}(x^T a) = a$
- $\dfrac{\partial}{\partial x}(x^T x) = 2x$
- $\dfrac{\partial}{\partial x}(x^T A x) = (A + A^T)x$；若 $A$ 对称，$= 2Ax$
- $\dfrac{\partial}{\partial x}(x^T A y) = A^T y$；$\dfrac{\partial}{\partial y}(x^T A y) = A x$
- $\dfrac{\partial}{\partial x}\,(A x) = A$（Jacobian）
- $\dfrac{\partial}{\partial x}\,(x^T A^T b) = A^T b$；$\dfrac{\partial}{\partial b}\,(x^T A^T b) = A x$

#### 1.7.3 常用矩阵求导（对矩阵求导）
- $\dfrac{\partial}{\partial X}\, \mathrm{tr}(A^T X) = A$；$\dfrac{\partial}{\partial X}\, \mathrm{tr}(A X) = A^T$
- $\dfrac{\partial}{\partial X}\, \mathrm{tr}(A X B) = A^T B^T$
- $\dfrac{\partial}{\partial X}\, \mathrm{tr}(X^T A X B) = A X B + A^T X B^T$；若 $A,B$ 对称，可写为 $2 A X B$
- $\dfrac{\partial}{\partial X}\, \|X\|_F^2 = 2X$

#### 1.7.4 与行列式、逆相关的导数
- $\dfrac{\partial}{\partial X}\, \log|X| = (X^{-1})^T$（$X$ 可逆）
- $\dfrac{\partial}{\partial X}\, |X| = |X|(X^{-1})^T$
- $\dfrac{\partial}{\partial X}\, \mathrm{tr}(X^{-1}A) = - (X^{-1} A X^{-1})^T$
- 若 $f(X) = x^T X^{-1} x$，则 $\dfrac{\partial f}{\partial X} = - (X^{-1} x x^T X^{-1})^T$

#### 1.7.5 多元统计常用型
- 二次型梯度：$\nabla_x \big[(x-\mu)^T \Sigma^{-1} (x-\mu)\big] = 2\,\Sigma^{-1}(x-\mu)$（$\Sigma$ 对称正定）
- 似然中常见项：$\dfrac{\partial}{\partial \Sigma}\Big( \log|\Sigma| + (x-\mu)^T \Sigma^{-1}(x-\mu) \Big) = (\Sigma^{-1})^T - (\Sigma^{-1}(x-\mu)(x-\mu)^T \Sigma^{-1})^T$
- 多元正态对 $\mu$ 的梯度：$\nabla_\mu \big[(x-\mu)^T \Sigma^{-1} (x-\mu)\big] = -2\,\Sigma^{-1}(x-\mu)$
- 多元正态对 $\Sigma$ 的梯度（简写）：$\nabla_\Sigma \big[-\tfrac{1}{2}\log|\Sigma| - \tfrac{1}{2}(x-\mu)^T \Sigma^{-1} (x-\mu)\big] = -\tfrac{1}{2}(\Sigma^{-1})^T + \tfrac{1}{2}(\Sigma^{-1}(x-\mu)(x-\mu)^T \Sigma^{-1})^T$
- 迹形式等价：$(x-\mu)^T \Sigma^{-1} (x-\mu) = \mathrm{tr}\big(\Sigma^{-1} (x-\mu)(x-\mu)^T\big)$，便于与矩阵求导配合。

> 小贴士：保持维度一致和矩阵是否对称是避免符号错误的关键；需要梯度为对称矩阵时，可在结果上再取 $\operatorname{sym}(\cdot)$。


## 学习目标
- [ ] 掌握矩阵基本运算
- [ ] 理解特征值与特征向量的几何意义
- [ ] 掌握Kronecker乘积的定义与重要性质
- [ ] 掌握拉直运算的定义与应用
- [ ] 理解Kronecker乘积与拉直运算的关系
- [ ] 能够应用矩阵代数解决实际问题

## 参考资源
