# 数值代数精讲（三）：特征值计算、对称特征值问题与 SVD

> **教材**：徐树方等《数值线性代数（第二版）》第 6、7 章。
> **记号**：$\lambda(A)$ 特征值；$\rho(A)$ 谱半径；$||\cdot||_2$ 谱范数；`A*` 共轭转置（实矩阵即转置 `Aᵀ`）。

---

## 1. 非对称特征值问题（第 6 章）

### 1.1 基本概念与敏感性

- 特征方程 $\det(\lambda I-A)=0$；代数重数/几何重数；可对角化条件（几何重数=代数重数，或最小多项式无重根）；Jordan 标准形。
- **条件数**：设 λ 为单特征值，右特征向量 $Ax=\lambda x$、左特征向量 $y*A=\lambda y*$。扰动 `A+E` 的特征值变化一阶：

$$\delta\lambda \approx (y*Ex)/(y*x) \Rightarrow |\delta\lambda| \le ||E||_2 / ( |y*x|/(||y||_2||x||_2) ) .$$


- **对称/正规矩阵**：可取正交特征向量，$|y*x|/(||y||||x||)=1$，特征值条件数 =1（良态；绝对误差 ≤||E||₂）。
- **非正规矩阵**可能极敏感：如 $A=[[1, 10^6],[0,1]]$，$\delta A$ 小可使特征值大幅移动；Jordan 块 $J_m(\lambda)$ 的扰动开 `m` 次方根 $O(\epsilon^{1/m})$。
- 特征值扰动定理（Bauer–Fike 了解）：若 `A` 可对角化 $A=X\Lambda X^{-1}$，则 $|\lambda_i(A+E)-\lambda_i(A)|\le\kappa_2(X)||E||_2$ 某匹配。

### 1.2 幂法（Power method）

设 `A` 可对角化，特征值排序 $|\lambda_1|>|\lambda_2|\ge\ldots\ge|\lambda_n|$（主特征值唯一），对应右特征向量 $v_1,\ldots,v_n$；初值 $x_0$ 且 $v_1$ 分量不为 0。

**算法**（归一化版本）：

$$y_k = A x_{k-1} ; \quad x_k = y_k / ||y_k||_\infty \text{（或} 2-\text{范数）} ; \quad \mu_k = (x_k^{T} A x_k)/(x_k^{T}x_k) (Rayleigh \text{商}) .$$


- 收敛：$x_k \to \pm v_1/||v_1||$，$\mu_k\to\lambda_1$；线性收敛速度 $O((|\lambda_2/\lambda_1|)^k)$。
  - 由 $A^k x_0 = \sum c_i \lambda_i^k v_i = \lambda_1^k(c_1v_1+\sum_{i\ge2}c_i(\lambda_i/\lambda_1)^k v_i)$。
- **对称矩阵**：Rayleigh 商误差 $O((|\lambda_2|/|\lambda_1|)^{2k})$（比特征向量快一倍）；$|\lambda_1|$ 最大绝对值。
- **缺点**：|$\lambda_2$|/|$\lambda_1$|≈1 时很慢；不能求复/负主特征（实矩阵振荡）；需 $\lambda_1$ 唯一且初始有分量。加速：Aitken/外推（了解）。
- **反幂法（inverse iteration）**：对 $A-\sigma I$ 做幂法/解 $(A-\sigma I)y_k=x_{k-1}$；收敛到**最接近 σ** 的特征值，速度 $\max_{\lambda\ne\lambda_j} |\lambda_j-\sigma|/|\lambda-\sigma|$；σ 接近 λ 时很快。Rayleigh 商迭代 $\sigma_k=\mu_k$（对称时三阶/二阶收敛，了解）。
- **求其他特征值**：deflation（降阶，如 Householder 相似化后针对子块）；子空间迭代/正交迭代（了解）。

### 1.3 QR 算法

**基本 QR 迭代**：$A_0=A$；对 k=0,1,…：

$$\begin{gathered}
A_k = Q_k R_k \quad \text{（}QR \text{分解）}; \\
A_{k+1} = R_k Q_k \quad \text{（}= Q_k^{T} A_k Q_k \text{正交相似）}.
\end{gathered}$$


- 保持特征值、对称性、Hessenberg 形；若 A 可对角且特征值模互异，收敛到上三角（Schur 形），对角元按 |λ| 排序（了解大致）。
- 收敛慢（线性，比例 |$\lambda_{i+1}$/$\lambda_i$|）；实际用**位移**。

**带位移 QR**：

$$A_k - \mu_k I = Q_k R_k ; \quad A_{k+1}=R_k Q_k + \mu_k I .$$


- **Wilkinson 位移**（对 Hessenberg 右下 2×2 块取较接近的特征值）使收敛加速（对称三对角情形三阶收敛）；
- **实矩阵复特征对**：用双位移（Francis QR）保持实运算，收敛到实 Schur 形（对角块 1×1 实特征值、2×2 复共轭块）；
- **预处理**：先用 Householder 相似变换把 A 化为**上 Hessenberg 形**（$H=Q^{T}AQ$），减少每步 QR 代价（O(n²) vs O(n³)）；
- **降阶（deflation）**：当次对角元 $a_{k+1,k}$ 足够小（$\le\epsilon(|a_{kk}|+|a_{k+1,k+1}|)$）置零，分裂成子问题；迭代到所有块 1×1（或对称/实 Schur 块）；最后用反幂/解三角形求特征向量。
- **隐式 QR（Francis）**：用 Hessenberg 结构隐式做位移与正交变换，保持相似性与 Hessenberg 形，数值稳定（了解算法框架）。

**QR 算法与幂法的关系**：QR 迭代相当于子空间迭代 + Rayleigh 商；对对称矩阵，$A_k$ 的列空间逼近不变子空间；位移加速。

### 1.4 常见题型

1. 幂法：给 A、x0 迭代 2–3 步，求 μ；判断收敛率；何时失效？反幂法求最接近 σ 的特征值。
2. QR 算法：写一步 QR 迭代；说明相似性/特征值保持；位移作用；实 Schur 形块结构。
3. 扰动：给非正规矩阵和 $\delta A$ 估计特征值变化（条件数 $1/(|y^{T}x|/(||y||||x||))$）；对称情形条件数 1。
4. 算法选择：求最大/最小/指定特征值/全部特征值分别用什么方法。

---

## 2. 对称特征值问题（第 7 章）

### 2.1 基本性质

$A=A^{T}$（实对称）：

- 特征值全为实数；属于不同特征值的特征向量正交；可取标准正交特征向量组 $A=Q\Lambda Q^{T}$。
- 特征值条件数 1（绝对），特征向量在特征值分离时良态；但重特征值/近重特征值的特征向量不唯一/敏感。
- 常用方法：Jacobi 旋转、三对角化 + QR（对称）、二分/逆迭代求单个特征值、divide-and-conquer（了解）。

### 2.2 Jacobi 方法

**思想**：用一串正交相似变换（Givens/Jacobi 旋转）逐个消去非对角元，使 A 趋近对角阵（对角元 → 特征值）。

对第 (p,q) 元素选旋转 $J(p,q,\theta)$（在 (p,q) 平面旋转）：

$$A' = J^{T}AJ ,$$


选 θ 使 $a'_{pq}=0$：

$$\begin{gathered}
cot(2\theta) = (a_{qq}-a_{pp})/(2a_{pq}) \quad \text{，} \\
c=\cos\theta, s=\sin\theta \text{满足} (c,s) \text{由} \tan2\theta \text{确定} .
\end{gathered}$$


- **每次旋转**：only rows/cols p,q 变化，O(n)；一次 sweep 消去所有非对角元（n(n−1)/2 个旋转），O(n³)；
- **收敛**：Frobenius 范数非对角部分单调下降；经典 Jacobi 二次收敛（长期）；循环 Jacobi 每次 sweep O(n³)，总迭代常 6–10 sweeps；A 对称时每次旋转后对角元保持/趋向特征值；
- 适合大特征值/重特征值、求全部特征值与特征向量，并行性好；但比 QR 慢（QR 先三对角化更快）。
- **旋转公式**（考试可能给）：$t = \tan\theta = sign(\tau)/(|\tau|+\sqrt{1+\tau^{2}})$，$\tau=(a_{qq}-a_{pp})/(2a_{pq})$；$c=1/\sqrt{1+t^{2}}, s=tc$。

### 2.3 对称三对角化 + QR

- **Householder 三对角化**：用 n−2 次 Householder 相似变换把对称 A 化为对称三对角 T（$T=Q^{T}AQ$），保持对称性，O(n³) 一次；之后 QR 迭代每步 O(n)（使用隐式位移/Wilkinson）。
- **对称 QR 迭代**：隐式 QR（Wilkinson 位移）作用在三对角 T 上，三阶收敛；特征值即为对角元极限；特征向量可由累积正交变换恢复；O(n²) 特征值 + O(n³) 特征向量。
- **二分法/Sturm 序列**：三对角矩阵的特征值计数（$T-\lambda I$ 的 Sturm 序列/顺序主子式符号变化），可二分求指定特征值（O(n) per 求值）；结合逆迭代求特征向量。
- **divide-and-conquer**：分块 + 秩一拼接，适合大矩阵全部特征值（了解）。

### 2.4 对称特征值常见题型

1. 给对称 A 化三对角（Householder 一列）；写 QR 一步（给位移）；
2. Jacobi 旋转求 θ、更新 A 一次；
3. 特征值计数/二分区间（Sturm 序列）；
4. 证明对称矩阵特征值实、特征向量正交；Rayleigh 商极值性质 $\lambda_{\mathrm{\min}}\le x^{T}Ax/x^{T}x\le\lambda_{\mathrm{\max}}$（Courant–Fischer 了解）。

---

## 3. 奇异值分解（SVD，第 7 章 §7.6）

### 3.1 定义与基本性质

对任意 $A\in R^{m\times n}$（m≥n 或 m<n 均可）：

$$\begin{gathered}
A = U \Sigma V^{T} , \\
U\in R^{m\times m} \text{正交}, V\in R^{n\times n} \text{正交}, \\
\Sigma = \operatorname{diag}(\sigma_1,\ldots,\sigma_r) \text{块（}r=\operatorname{rank} A\text{；其余零）}, \sigma_1\ge\sigma_2\ge\ldots\ge\sigma_r>0 .
\end{gathered}$$


- $\sigma_i$ 为奇异值，$\sigma_i^{2} = \lambda_i(A^{T}A)$（非零特征值）；`A` 的 2-范数 $||A||_2=\sigma_1$，Frobenius $||A||_F=\sqrt{\sum\sigma_i^{2}}$，$cond_2(A)=\sigma_1/\sigma_r$（满秩时）。
- 列/行空间：$u_i$（A 的左奇异向量）张成列空间 `R(A)`，$v_i$ 张成行空间；零空间由剩余 $v_i$ 张成。
- 若 A 对称半正定：SVD 与特征分解一致（$\lambda_i$=$\sigma_i$）；一般矩阵特征值 ≠ 奇异值（如非正规矩阵）。
- **与对称特征值关系**：`[[0,A],[Aᵀ,0]]` 的特征值为 ±$\sigma_i$（及零），是求 SVD 的一个途径（但不高效）。

### 3.2 计算

- **不推荐**显式形成 AᵀA 求特征值（条件数平方、小奇异值精度损失）；经典方法：**双对角化 + QR**（Golub–Kahan）：用 Householder 把 A 化为上双对角 `B`（$A=U_1 B V_1^{T}$），再对 B 做带隐式位移的 QR（SVD 迭代）；最后累积 U,V。
- 大矩阵/稀疏：Lanczos（求最大/部分奇异值）、随机化 SVD（了解）。
- **低秩近似（Eckart–Young）**：对 A 的 SVD，截断前 k 个奇异值：

$$A_k = \sum_{i=1}^k \sigma_i u_i v_i^{T}$$


是 rank≤k 矩阵中 Frobenius 范数误差最小者，误差 $\sqrt{\sum_{i>k}\sigma_i^{2}}$（谱范数误差 $\sigma_{k+1}$）。
- **伪逆/最小二乘**：$A^{+}=V\Sigma^{+}U^{T}$，$\Sigma^{+}$ 非零奇异值取倒数；$x*=A^{+}b$ 是 LS 最小范数解；rank r<n 时解不唯一。
- **数值秩**：奇异值按阈值（如 $tol=\max(m,n)\cdot\epsilon\cdot\sigma_1$）截断。

### 3.3 例子

$A=[[1,1],[0,0]]$：$A^{T}A=[[1,1],[1,1]]$，特征值 2,0 ⇒ $\sigma_1=\sqrt{2}, \sigma_2=0$；$v_1=(1,1)/\sqrt{2}$, $v_2=(1,-1)/\sqrt{2}$；$u_1=Av_1/\sigma_1=(\sqrt{2},0)/\sqrt{2}=(1,0)$，可补 $u_2=(0,1)$；$A=\sigma_1u_1v_1^{T}$；rank1，$A^{+}=V\Sigma^{+}U^{T}=[[1/2,0],[1/2,0]]$。

### 3.4 SVD 常见题型

1. 给 2×2 A 求 SVD（特征值 AᵀA 或直接观察）、伪逆、最小二乘解；
2. 证明 $||A||_2=\sigma_1$、$||A||_F^{2}=\Sigma\sigma_i^{2}$、Eckart–Young；
3. 求数值秩/用 SVD 解 LS/最小范数解；
4. 比较特征值分解/SVD 对非正规矩阵的区别（例 `[[0,1],[0,0]]` 特征值全 0，但奇异值 1,0）；
5. 证明对称 A 的奇异值=|$\lambda_i$|。

---

## 4. 综合自测（第 4–7 章）

1. 写 Jacobi/G–S/SOR 迭代矩阵和收敛判别；$A=[[4,1],[1,3]]$ 求 $\rho_J, \rho_{\mathrm{GS}}$。
2. 证明严格对角占优 ⇒ Jacobi 收敛；A SPD ⇒ G–S 收敛。
3. SOR 最优 ω：$\rho_J=0.8$ 时 $\omega_{\mathrm{opt}}$ 与 $\rho(G_\omega opt)$。
4. CG：证明 $p_k$ 的 A-共轭性与 $r_k$ 的正交性；对 2×2 SPD 做两步。
5. 幂法：给定 A、x0 迭代两步并求 Rayleigh 商；说明收敛率与失效情形。
6. 反幂法：给 σ 说明收敛到哪个特征值；Rayleigh 商迭代作用。
7. QR 算法：写一步；说明为何做 Hessenberg 化+位移；实 Schur 形块结构。
8. 特征值敏感性：给对称与非正规例说明“非正规可病态”；写出条件数公式。
9. Jacobi 旋转：给 2×2 对称 A 求 θ、更新一次。
10. 对称三对角 QR 与 Sturm 二分：说明求全部/单个特征值的过程与复杂度。
11. SVD：给 A 求 $\Sigma,U,V$；求 $||A||_{2},\kappa_{2},A^{+}$；说明与 `AᵀA` 特征值关系。
12. Eckart–Young：写截断 SVD 与误差公式。

### 答案要点

1. 见文件二 §2；$\rho_J=1/\sqrt{12}\approx0.2887$，$\rho_{\mathrm{GS}}=1/12\approx0.0833$。
2. $||G_J||_\infty<1$；G–S 能量法：$e_{k+1}$ 使 $||e||_A$ 不增且严格减（非零）；或用矩阵谱。
3. $\omega_{\mathrm{opt}}=2/(1+\sqrt{1-0.64})=2/(1+0.6)=1.25$；$\rho=\omega_{\mathrm{opt}}-1=0.25$。
4. 见文件二 §4；2×2 例 x2=(2/3,−1/3)。
5. $\mu_k=(x_k^{T}Ax_k)/(x_k^{T}x_k)$；$x_k\approx\pm v_{1}$ 误差 $O(|\lambda_{2}/\lambda_{1}|^k)$；若 $|\lambda_{1}|=|\lambda_{2}|$ 或初值缺 v1、或复主特征时失效。
6. 反幂法找最接近 σ 的特征值，速度 $\max_{other} |\lambda-\sigma|/|\mu-\sigma|$；Rayleigh 商迭代把 σ 取当前 Rayleigh 商，收敛更快（对称三阶）。
7. $A=QR$，$A'=RQ$ 正交相似；Hessenberg 化降低每步 QR 代价；位移加速并分离特征值；实 Schur 形为 1×1 实块与 2×2 复共轭块上三角。
8. 对称条件数 1；单特征值条件数 $1/(|y^{T}x|/(||y||||x||))$，非正规 yᵀx 可很小；Jordan 块扰动 $O(\epsilon^{1/m})$。
9. 见 §2.2；$\tau=(a_{\mathrm{qq}}-a_{\mathrm{pp}})/(2a_{\mathrm{pq}})$，$t=sign(\tau)/(|\tau|+\sqrt{1+\tau^{2}})$，$c=1/\sqrt{1+t^{2}}, s=tc$；更新 $a'_{pp}=c^{2}a_{\mathrm{pp}}-2cs a_{\mathrm{pq}}+s^{2}a_{\mathrm{qq}}$ 等。
10. 三对角化 O(n³) 一次；QR 每步 O(n)（隐式位移），总 O(n²) 求全部特征值；Sturm 序列 O(n) 计数、二分 O(n log(1/ε)) 求单个特征值；特征向量逆迭代 O(n) per。
11. 见 §3.3；$\sigma_i=\sqrt{\lambda_i}(A^{T}A)$；$||A||_{2}=\sigma_1$；$\kappa=\sigma_1/\sigma_r$；$A^{+}=V\Sigma^{+}U^{T}$。
12. $A_k=\Sigma_{i\le k}\sigma_iu_iv_i^{T}$；$||A-A_k||_F=\sqrt{\Sigma_{i>k}\sigma_i^{2}}$（谱范数 $\sigma_{k+1}$）。
