# 数理统计精讲（三）：贝叶斯、非参数、回归与 Logistic

> **对应课件**：`bayes_beamer_zh.pdf`、`nonparametric_estimation_beamer_zh_v26.pdf`、`linear_regression_beamer_zh_v5.pdf`、`logistic_mle_beamer.pdf`（及黑板 Logistic 作业）。
> **教材**：Hogg 第 9、11 章及相应讲义。
> **约定**： $f(x|\theta)$ 常写作带参数 θ 的密度；`∝` 表示“作为参数/未知量的函数，差一个与参数无关的常数因子”。

---

# 第一部分：贝叶斯估计（第 11 章）

## 1. 基本公式与计算流程

- **先验** $\pi(\theta)$，**似然** $f(x|\theta)$（i.i.d. 为 $\prod f(x\_i|\theta)$）；
- **后验**：

$$\pi(\theta|x) = f(x|\theta)\pi(\theta) / \int f(x|t)\pi(t)dt \quad ∝ \quad \pi(\theta)\cdot\prod_{i=1}^n f(x_i|\theta) .$$


- **流程**：写先验×似然 → 把“与 θ 无关的因子”丢掉 → 认出是哪个已知分布 / 归一到 1（或数值积分）。
- **离散参数**：把积分换成求和： $P(\Theta=t\_j|x) ∝ p\_j P(x|\Theta=t\_j)$。
- **共轭先验**：后验与先验同族（计算最省事；考试主要考三个共轭）。

## 2. 三个共轭模型（必背，含推导）

### (1) Beta–Bernoulli

模型： $X\_i\sim Bernoulli(\theta)$ i.i.d.， $s=\Sigma x\_i$；先验 $\theta\sim Beta(\alpha,\beta)$：

$$\pi(\theta) ∝ \theta^{\alpha-1}(1-\theta)^{\beta-1}, \quad 0<\theta<1 .$$


似然 $L(\theta)=\theta^s(1-\theta)^{n-s}$。后验：

$$\begin{gathered}
\pi(\theta|x) ∝ \theta^{s+\alpha-1}(1-\theta)^{n-s+\beta-1} \\
\Rightarrow \quad \theta|x \sim \quad Beta(\alpha+s, \beta+n-s) .
\end{gathered}$$


- 后验均值： $E\lbrack \theta|x\rbrack =(\alpha+s)/(\alpha+\beta+n)$ = 先验均值 $\alpha/(\alpha+\beta)$ 与样本比例 `s/n` 的加权平均（权重 $(\alpha+\beta)$ 与 n）。
- MAP：当 $\alpha>1,\beta>1$ 时 $(\alpha+s-1)/(\alpha+\beta+n-2)$。
- 后验预测（下一次成功）：

$$P(X_{\mathrm{new}}=1|x)=E\lbrack \theta|x\rbrack =(\alpha+s)/(\alpha+\beta+n) .$$


（更一般：给出 `x` 与 $\theta$ 时 $X\_{\mathrm{new}} \perp x$，故预测概率是后验均值；Beta-Binomial 预测分布。）

### (2) Gamma–Poisson

模型： $X\_i\sim Poisson(\lambda)$ i.i.d.， $s=\Sigma x\_i$；先验 $\lambda\sim Gamma(\alpha, rate \beta)$（**率参数**）：

$$\pi(\lambda) ∝ \lambda^{\alpha-1} e^{-\beta\lambda}, \quad \lambda>0 .$$


似然 $L(\lambda) ∝ \lambda^s e^{-n\lambda}$。后验：

$$\begin{gathered}
\pi(\lambda|x) ∝ \lambda^{\alpha+s-1} e^{-(\beta+n)\lambda} \\
\Rightarrow \quad \lambda|x \sim \quad Gamma(\alpha+s, rate \beta+n) .
\end{gathered}$$


- 若用**尺度参数** $\sigma=1/\beta$，则后验尺度 $1/(\beta+n)$（不要混）。
- 后验均值 $(\alpha+s)/(\beta+n)$；后验预测（下一次计数）：

$$P(X_{\mathrm{new}}=k|x)=\int e^{-\lambda}\lambda^k/k! \cdot \pi(\lambda|x)d\lambda$$


为负二项（Gamma–Poisson 混合）；预测均值 $E\lbrack X\_{\mathrm{new}}|x\rbrack =E\lbrack \lambda|x\rbrack =(\alpha+s)/(\beta+n)$。

### (3) Normal–Normal（方差已知）

模型： $X\_i\sim N(\theta,\sigma^{2})$ i.i.d.（σ² 已知）， ${\bar{x}}$ 为样本均值；先验 $\theta\sim N(\mu\_0,\tau\_0^{2})$。

记**精度**（方差的倒数）：先验 $w\_0=1/\tau\_0^{2}$，数据 $w\_x=n/\sigma^{2}$。则后验 $\theta|x\sim N(\mu\_n,\tau\_n^{2})$：

$$\begin{gathered}
w_n = w_0 + w_x = 1/\tau_0^{2} + n/\sigma^{2} , \\
\mu_n = (w_0 \mu_0 + w_x {\bar{x}})/w_n , \\
\tau_n^{2} = 1/w_n .
\end{gathered}$$


等价地：

$$\begin{gathered}
\mu_n = \lbrack  (n/\sigma^{2}){\bar{x}} + (1/\tau_0^{2})\mu_0 \rbrack  / \lbrack  n/\sigma^{2} + 1/\tau_0^{2} \rbrack  , \\
1/\tau_n^{2} = n/\sigma^{2} + 1/\tau_0^{2} .
\end{gathered}$$


- 后验均值是“先验均值”与“样本均值”的**精度加权平均**；样本越多/越精确，权重越大。
- 若 $\sigma^{2}$ 未知，共轭先验为 Normal–Gamma（或 Inverse-Gamma）；本课程重点是 σ² 已知情形。

## 3. 损失函数与贝叶斯点估计

给定数据 x，后验 $\pi(\theta|x)$。常用损失 $\ell(\theta,a)$ 与行动 a（估计值）：

| 损失 $\ell(\theta,a)$ | 最优估计（最小后验风险） | 推导要点 |
|---|---|---|
| 平方损失 $(\theta-a)^{2}$ | **后验均值** $E\lbrack \theta\vert x\rbrack$ | $E\lbrack (\theta-a)^{2}\vert x\rbrack =\operatorname{Var}+ (a-E\theta)^{2}$，对 a 最小 |
| 绝对损失 $\vert \theta-a\vert$ | **后验中位数** | 对 a 求次导 / 分位数；任何中位数 |
| 0–1 损失 $1\lbrace \vert \theta-a\vert >\epsilon\rbrace$（ε→0） | **MAP**（后验密度的众数） | 最小化错误概率⇔最大化后验密度 |
| 离散 0–1 损失 | **最大后验（MAP）** $argmax P(\Theta=t\_j\vert x)$ | 同上 |

**注意**：连续情形 MAP 是“后验密度的最大值点”，不是后验均值；后验偏态时两者差异明显。

## 4. 可信区间、后验预测与决策

- **可信区间（credible interval）** $1-\alpha$： $P(l\le\theta\le u|x)=1-\alpha$（posterior probability）。等尾取 `l,q` 为后验 $\alpha/2$、 $1-\alpha/2$ 分位数。
  - 与**置信区间**的区别：置信区间的 95% 是“重复抽样下区间覆盖 θ 的频率”；可信区间是“给定数据下 θ 落在区间的后验概率”，不能混用解释。
- **后验预测**： $P(Y\in A|x)=\int P(Y\in A|\theta) \pi(\theta|x)d\theta$（给定 θ，Y 与样本条件独立）。
  - 例：Bernoulli + Beta 后验 → 预测成功概率 $(\alpha+s)/(\alpha+\beta+n)$；预测未来 m 次中成功 k 次为 Beta-Binomial。
- **决策阈值（不等代价）**：设判正类（如“有病/违约”）的后验概率 $p=P(Y=1|x)$；误报（把 0 判 1）代价 $c\_{\mathrm{FP}}$，漏报（把 1 判 0）代价 $c\_{\mathrm{FN}}$。期望代价：
  - 判 1： $(1-p)c\_{\mathrm{FP}}$；判 0： $p c\_{\mathrm{FN}}$。判 1 当 $p c\_{\mathrm{FN}} > (1-p)c\_{\mathrm{FP}}$，即

$$p > c_{\mathrm{FP}}/(c_{\mathrm{FP}} + c_{\mathrm{FN}}) .$$


等代价时阈值 `1/2`。
- **贝叶斯网络/朴素贝叶斯**：
  - 联合分解 $p(z\_1,\ldots,z\_m)=\prod\_j p(z\_j | z\_{pa(j)})$（有向无环图）；
  - 朴素贝叶斯： $p(y,x\_1,\ldots,x\_d)=p(y)\prod\_j p(x\_j|y)$；参数由计数（或后验）估计；决策用后验概率 + 代价阈值。
- **非共轭情形**：数值积分（网格）。技巧：计算 $\log h(t\_j)=\log \pi(t\_j)+\log L(t\_j)$，减去最大值防止溢出，取指数归一化；网格要够细，尾部要截断检查。

## 5. 常见题型

1. 给先验+模型，求后验（Beta-Bernoulli/Gamma-Poisson/Normal-Normal）；
2. 求后验均值/中位数/MAP；比较平方/绝对/0–1 损失；
3. 求 $1-\alpha$ 可信区间；
4. 后验预测（下一次/未来计数）；
5. 共轭先验参数含义（如 Beta(α,β) 的 $\alpha+\beta$ 相当于先验样本量）；
6. 朴素贝叶斯计数、后验概率、代价阈值分类。

---

# 第二部分：非参数估计

## 6. 核密度估计（KDE）

给定 $X\_1,\ldots,X\_n$ i.i.d. 密度 f，核 `K`、窗宽 $h>0$：

$${\hat{f}}_h(x) = (1/(nh))\cdot\sum_{i=1}^n K( (x-X_i)/h ) .$$


**核的条件**（常用高斯核、Epanechnikov、均匀核）：

$$\begin{gathered}
K\ge0, \quad \int K(u)du=1, \quad \int uK(u)du=0\text{（对称）}, \\
\mu_2(K)=\int u^{2}K(u)du<\infty, \quad R(K)=\int K^{2}(u)du<\infty .
\end{gathered}$$


- ${\hat{f}}\_h\ge0$、 $\int{\hat{f}}\_h=1$（因 K 非负且积分为 1）；
- ${\hat{f}}\_h$ 是 f 的“每个观测放一个小核”的平均。

### 6.1 偏差、方差与 MSE

当 $h\to0$， $nh\to\infty$，f 充分光滑：

$$\begin{gathered}
E\lbrack {\hat{f}}_h(x)\rbrack  = f(x) + (h^{2}/2)\cdot\mu_2(K)\cdot f''(x) + o(h^{2}) , \\
Bias({\hat{f}}_h(x)) \approx (h^{2}/2)\cdot\mu_2(K)\cdot f''(x) ,
\end{gathered}$$

$$\operatorname{Var}({\hat{f}}_h(x)) \approx f(x)\cdot R(K)/(n h) .$$


因此

$$\begin{gathered}
MSE(x) = Bias^{2} + \operatorname{Var} \\
\approx (\mu_2(K)^{2} \lbrack f''(x)\rbrack ^{2} / 4)\cdot h^{4} + f(x)R(K)/(n h) .
\end{gathered}$$


**最优点态窗宽**（对 x 或积分 AMSE）：

$$h_{\mathrm{opt}}(x) = \{ f(x)R(K) / ( \mu_2(K)^{2} \lbrack f''(x)\rbrack ^{2} ) \}^{1/5} \cdot n^{-1/5} ,$$


即量级

$$h_{\mathrm{opt}} \asymp n^{-1/5} .$$


- 直观：`h` 小 → 偏差小、方差大（毛刺）；`h` 大 → 方差小、偏差大（过平滑）；牺牲偏差/方差以最小化 MSE 的平衡给出 $n^{-1/5}$。
- 若 f″=0（如均匀密度内部）或 f″ 变号，局部最优常数变化；实际用 CV 选 h。
- **逐点均方相合（定理 1.1）**：K 满足条件、f 在 x 有界连续、 $h\_n\to0$、 $n h\_n\to\infty$ ⇒ $E\lbrack ({\hat{f}}\_{h\_n}(x)-f(x))^{2}\rbrack \to0$，从而依概率收敛。

## 7. Nadaraya–Watson 核回归

模型 $Y\_i=m(X\_i)+\epsilon\_i$， $m(x)=E\lbrack Y|X=x\rbrack$（不假定线性）；`g` 为 X 的密度， $\sigma^{2}(x)=\operatorname{Var}(Y|X=x)$。

估计：

$$\begin{gathered}
{\hat{m}}_h(x) = \lbrack  \sum_i K((x-X_i)/h) Y_i \rbrack  / \lbrack  \sum_i K((x-X_i)/h) \rbrack  \\
= \sum_i w_i(x) Y_i , \quad w_i(x)=K((x-X_i)/h)/\sum_{\mathrm{jK}}((x-X_j)/h) ,
\end{gathered}$$


（若 θ̂\_0(x)=∑K/ (nh)，则 ${\hat{m}}\_h = \sum K Y / \sum K$，注意归一化）。

**偏差/方差**（内点，f 充分光滑）：

$$\begin{gathered}
Bias({\hat{m}}_h(x)) \approx (h^{2}/2)\mu_2(K)\cdot\lbrack  m''(x) + 2 m'(x) g'(x)/g(x) \rbrack  , \\
\operatorname{Var}({\hat{m}}_h(x)) \approx \sigma^{2}(x)\cdot R(K) / (n h g(x)) , \\
MSE \approx A h^{4} + B/(n h) \quad \Rightarrow \quad h_{\mathrm{opt}} \asymp n^{-1/5} .
\end{gathered}$$


- 与 KDE 比较：都 $Bias=O(h^{2})$、 $\operatorname{Var}=O((nh)^{-1})$、 $h\_{\mathrm{opt}}\asymp n^{-1/5}$；KDE 偏差含 `f″`，回归偏差含 `m″+2m′g′/g`（因为分母也要估计）；回归方差多 $\sigma^{2}/g$。
- 局部多项式回归（若课程提及）：比 NW 边界偏差更好；本课重点 NW。

## 8. 留一交叉验证（LOOCV）

### 8.1 密度 CV

留一估计 ${\hat{f}}\_{-i,h}(x)$ 用去掉第 i 个观测的 n−1 个点做 KDE。若直接衡量 $({\hat{f}}\_{-i,h}(X\_i)-f(X\_i))^{2}$，但 $f(X\_i)$ 未知，不能算；改用无偏替代的**交叉积形式**：

$$CV_f(h) = \int {\hat{f}}_h^{2}(x) dx - (2/n) \sum_{i=1}^n {\hat{f}}_{-i,h}(X_i) .$$


**命题 4.1**：

$$\begin{gathered}
E\lbrack CV_f(h)\rbrack  = MISE(h) - \int f^{2}(x)dx , \\
\text{其中} MISE(h)=E\int({\hat{f}}_h(x)-f(x))^{2}dx .
\end{gathered}$$


（证明：展开 $MISE(h)=E\int{\hat{f}}\_h^{2} - 2E\int{\hat{f}}\_h f + \int f^{2}$。对每个 i， $E\lbrack {\hat{f}}\_{-i,h}(X\_i)\rbrack  = E\int{\hat{f}}\_h(x)f(x)dx$（留一估计与 $X\_i$ 独立，用两独立样本的期望核实），故 $E\lbrack CV\_f(h)\rbrack  = E\int{\hat{f}}\_h^{2} - 2E\int{\hat{f}}\_h f = MISE(h) - \int f^{2}$；即 `E[CV]` 与 MISE 只差与 h 无关的常数，最小化位置相同。）

### 8.2 回归 CV

$$CV_m(h) = (1/n) \sum_{i=1}^n \lbrack  Y_i - {\hat{m}}_{-i,h}(X_i) \rbrack ^{2} .$$


- 必须把 $(X\_i,Y\_i)$ 整对删掉（若只删 $Y\_i$ 不删 $X\_i$，仍用 $X\_i$ 的核权重，会有信息泄漏、偏乐观）。
- 选 h：候选 $h = c\cdot n^{-1/5}$（如 c 从 0.5 到 2 粗搜再细搜），取 CV 最小；若落在边界扩大范围。
- 两种 CV 比较：

|  | 密度 CV | 回归 CV |
|---|---|---|
| 留出 | $X\_i$（用其他 X 估 f） | $(X\_i,Y\_i)$ 整对 |
| 准则 | $CV\_f(h)$（越小越好） | $CV\_m(h)$（越小越好） |
| 目标 | 密度 MISE | 条件均方误差 |

## 9. 非参数常见题型

1. 给 K、h、数据求 ${\hat{f}}\_h(x)$ 或 ${\hat{m}}\_h(x)$；
2. 推导/验证偏差、方差主项；求 $h\_{\mathrm{opt}}$ 阶及常数；
3. 解释 h 太大/太小对偏差-方差的影响；
4. 写 LOOCV 两个公式；解释为什么删去观测/为什么用交叉积；
5. 判断核是否满足条件（对称、非负、积 1、有限二阶矩）；
6. 比较 KDE 与 NW 偏差/方差/带宽阶。

---

# 第三部分：线性回归

## 10. 一元正态线性回归

模型： $Y\_i = \alpha + \beta x\_i + \epsilon\_i$， $\epsilon\_i$ i.i.d. $N(0,\sigma^{2})$（ $x\_i$ 非随机、不全相同）。 $Y\_i$ 独立 $N(\alpha+\beta x\_i,\sigma^{2})$。

### 10.1 最小二乘估计

$$Q(a,b) = \sum_{i=1}^n (Y_i - a - b x_i)^{2} ,$$


正规方程：

$$\sum(Y_i - {\hat{\alpha}} - {\hat{\beta}} x_i)=0 , \quad \sum x_i(Y_i - {\hat{\alpha}} - {\hat{\beta}} x_i)=0 .$$


记 $S\_{\mathrm{xx}} = \sum(x\_i-{\bar{x}})^{2}$， $S\_{\mathrm{xy}}=\sum(x\_i-{\bar{x}})(Y\_i-{\bar{Y}})$（也写 $SS\_{xx},SS\_{xy}$）：

$${\hat{\beta}} = S_{\mathrm{xy}}/S_{\mathrm{xx}} , \quad {\hat{\alpha}} = {\bar{Y}} - {\hat{\beta}} {\bar{x}} .$$


残差 $e\_i=Y\_i-{\hat{\alpha}}-{\hat{\beta}}x\_i$， $RSS=\sum e\_i^{2}$； $\sum e\_i=0$， $\sum x\_i e\_i=0$。

**最大似然**：在正态误差下， ${\hat{\alpha}},{\hat{\beta}}$ 与 OLS 相同； ${\hat{\sigma}}^{2}\_{\mathrm{ML}}=RSS/n$（有偏）；无偏 $s^{2}=RSS/(n-2)$。

### 10.2 分布与检验（σ² 未知，用 s²）

- ${\hat{\beta}} \sim \quad N(\beta, \sigma^{2}/S\_{\mathrm{xx}})$， ${\hat{\alpha}} \sim \quad N(\alpha, \sigma^{2}(1/n + {\bar{x}}^{2}/S\_{\mathrm{xx}}))$；
- ${\hat{\beta}}$ 与 `RSS` 独立（正态线性模型的正交分解）：

$$RSS/\sigma^{2} \sim \quad \chi^{2}(n-2) \Rightarrow E\lbrack RSS\rbrack =(n-2)\sigma^{2} \Rightarrow E\lbrack s^{2}\rbrack =\sigma^{2} .$$


- 斜率 t 统计量：

$$T = ({\hat{\beta}}-\beta)/(s/\sqrt{S}_{\mathrm{xx}}) \sim \quad t(n-2) .$$


- 置信区间与检验：
  - $\beta$ 的 $1-\delta$ 置信区间： ${\hat{\beta}} \pm t\_{n-2,1-\delta/2}\cdot s/\sqrt{S}\_{\mathrm{xx}}$；
  - $H\_0:\beta=\beta\_0$ vs $\ne$：计算 $|T(\beta\_0)|$，拒绝域 $> t\_{n-2,1-\delta/2}$；与 CI 对偶（ $\beta\_0$ 不在 CI 内 ⇔ 拒绝）。
- 因变量均值/预测的置信/预测区间（若讲）： ${\hat{Y}}\_0={\hat{\alpha}}+{\hat{\beta}}x\_0$，标准误根号下 $\sigma^{2}(1/n + (x\_0-{\bar{x}})^{2}/S\_{\mathrm{xx}})$（均值）或再加 $\sigma^{2}$（预测）。

**课件例 1.1（必会格式）**： $n=5, S\_{\mathrm{xx}}=10, {\hat{\beta}}=5.4, RSS=68.4$：

$$\begin{gathered}
s^{2}=68.4/(5-2)=22.8 , s=\sqrt{22.8}\approx4.775 , \\
SE({\hat{\beta}})=s/\sqrt{S}_{\mathrm{xx}}=\sqrt{22.8/10}=1.510 , \\
T(0)=5.4/1.510=3.576 > t_{3,0.975}=3.182 \Rightarrow \text{拒绝} \beta=0\text{；} \\
95\% CI: 5.4 \pm 3.182\times1.510 = (0.595, 10.205) .
\end{gathered}$$


## 11. 多元线性回归（矩阵形式）

模型 $Y = X\beta + \epsilon$， $X\in R^{n\times p}$ 列满秩（ $\operatorname{rank} X=p$）， $\epsilon\sim N\_n(0,\sigma^{2}I)$。

- OLS/MLE： ${\hat{\beta}}=(X^{T}X)^{-1}X^{T}Y$；无偏 $E {\hat{\beta}}=\beta$， $\operatorname{Cov}({\hat{\beta}})=\sigma^{2}(X^{T}X)^{-1}$。
- 残差 $e=Y-X{\hat{\beta}}$， $RSS=e^{T}e$； $RSS/\sigma^{2}\sim \chi^{2}(n-p)$； $s^{2}=RSS/(n-p)$ 无偏。
- 单个系数检验： $T\_j$ 用 $s\cdot\sqrt{(X^{T}X)^{-1}}\_{jj}$；CI： ${\hat{\beta}}\_j \pm t\_{n-p,1-\delta/2}\cdot s\cdot\sqrt{(X^{T}X)^{-1}}\_{jj}$。
- ${\hat{\beta}}$ 分布： ${\hat{\beta}}\sim N\_p(\beta,\sigma^{2}(X^{T}X)^{-1})$；线性组合 $c^{T}{\hat{\beta}}$ 用 $c^{T}(X^{T}X)^{-1}c$。

## 12. 回归常见易错点

- 自由度： $n-2$（一元）、 $n-p$（多元）；别写 n。
- $RSS/\sigma^{2}\sim \chi^{2}(n-p)$ 需要正态误差；OLS 无偏只需 $E\epsilon=0, \operatorname{Var}\epsilon=\sigma^{2}I$（Gauss–Markov）。
- $s^{2}$ 与 ${\hat{\sigma}}^{2}\_{\mathrm{ML}}=RSS/n$ 区别； $s^{2}$ 无偏、 ${\hat{\sigma}}^{2}\_{\mathrm{ML}}$ 有偏但一致。
- $SE({\hat{\beta}})=s/\sqrt{S}\_{\mathrm{xx}}$； $sqrt(s^{2}/S\_{\mathrm{xx}})$ 不要漏平方根。
- 把“不拒绝 H0”说成“接受 H0”不严谨。
- 多元中 $(X^{T}X)^{-1}$ 对角元不是 $1/\sum x\_{ij}^{2}$（除非列正交/中心化）。

---

# 第四部分：Logistic 位置模型 MLE（含作业）

## 13. 模型与基本计算

- 密度（位置参数 θ）：

$$\begin{gathered}
f(x;\theta) = e^{-(x-\theta)} / (1+e^{-(x-\theta)})^{2} , \quad x\in R ; \\
F_\theta(x) = 1/(1+e^{-(x-\theta)}) .
\end{gathered}$$


- 性质： $F\_\theta(\theta)=1/2$（θ 是总体中位数）；对称： $f(2\theta-x)=f(x)$； $f(x;\theta)=f\_0(x-\theta)$（位置族）。
- 逆变换抽样： $U\sim U(0,1) \Rightarrow X=\theta+\log(U/(1-U))$（解 $U=F\_\theta(x)$）。
- 似然（n 个观测）：

$$\begin{gathered}
L_n(t)=\prod e^{-(x_i-t)}/(1+e^{-(x_i-t)})^{2} , \\
\ell_n(t)= n t - \sum x_i - 2\sum \log(1+e^{t-x_i}) .
\end{gathered}$$


- 记 $p\_i(t)=F\_t(x\_i)=1/(1+e^{t-x\_i})$，则 $p\_i$ 是“在参数 t 下 $X\_i$ 的 CDF 值”。

## 14. 得分、Hessian 与唯一性

**Score**：

$$\begin{gathered}
Z_n(t)=\ell'_n(t)= n - 2\sum e^{t-x_i}/(1+e^{t-x_i}) \\
= \sum_{i=1}^n (2p_i(t)-1) .
\end{gathered}$$


（因 $e^{t-x\_i}/(1+e^{t-x\_i}) = 1-p\_i(t)$，故 $n-2\sum(1-p\_i)=2\sum p\_i-n=\sum(2p\_i-1)$。）

**Hessian**：

$$\ell''_n(t)=-2\sum p_i(t)(1-p_i(t)) < 0 .$$


故 $\ell\_n$ 严格凹。又 $t\to-\infty$ 时 $p\_i(t)\to1$， $Z\_n\to n>0$； $t\to+\infty$ 时 $p\_i(t)\to0$， $Z\_n\to-n<0$。因 $Z\_n=\ell'\_n$ 严格递减， $Z\_n(t)=0$ 在 `R` 中有唯一根，即 MLE。
（也可定位根在 $\lbrack \min x\_i, \max x\_i\rbrack$： $t=\min x\_i$ 时 $t\le x\_i$， $p\_i=F\_t(x\_i)\ge F\_t(t)=1/2 \Rightarrow Z\_n\ge0$； $t=\max x\_i$ 时 $p\_i\le1/2 \Rightarrow Z\_n\le0$。）
- MLE ${\hat{\theta}}\_n$ 为 $Z\_n(t)=0$ 唯一根（在 [min $x\_i$, max $x\_i$]）；严格凹保证全局最大。
- 等价方程： $\Sigma e^{\theta-x\_i}/(1+e^{\theta-x\_i}) = n/2$ 或 $\Sigma p\_i(\theta)=n/2$.

**Newton 迭代**：

$$\begin{gathered}
t_{k+1}=t_k - Z_n(t_k)/\ell''_n(t_k) \\
= t_k + Z_n(t_k) / \lbrack 2\sum p_i(t_k)(1-p_i(t_k))\rbrack  .
\end{gathered}$$


初值 `median(x)` 或 `(min x + max x)/2`； $\ell''<0$ 且严格凹，通常快速收敛；若步长越界可折半。

## 15. Fisher 信息与渐近性质

- 单个观测 score： $s\_\theta(X)=\partial\_\theta \log f(X;\theta) = 2F\_\theta(X)-1$。
  - 验证： $\log f(x;\theta) = -(x-\theta) - 2\log(1+e^{-(x-\theta)})$；对 θ 求导得

$$\begin{gathered}
s_\theta(x) = 1 - 2\cdot e^{-(x-\theta)}/(1+e^{-(x-\theta)}) \\
= 1 - 2(1 - p) = 2p - 1 = 2F_\theta(x) - 1 .
\end{gathered}$$

- $U=F\_\theta(X)\sim Uniform(0,1)$（概率积分变换，因 F 连续严格增）；故

$$I(\theta)=E\lbrack (2U-1)^{2}\rbrack =\int_0^1(2u-1)^{2}du = 1/3 .$$


（ $4/3-2+1=1/3$。）n 个样本 $I\_n=n/3$。
- CRLB： $\operatorname{Var}({\hat{\theta}})\ge3/n$；MLE 渐近达到：

$$\sqrt{n}({\hat{\theta}}_n-\theta) \to_D N(0,3) , \quad {\hat{\theta}}_n \approx N(\theta, 3/n) ,$$


标准误 $\sqrt{3/n}$。
- 数值：n=100 se=√0.03=0.1732；n=500 se=√0.006≈0.07746；n=1000 se=√0.003≈0.05477。
- 渐近置信区间： ${\hat{\theta}} \pm z\_{1-\alpha/2}\sqrt{3/n}$。

## 16. 黑板作业（Logistic MLE 模拟 5 问）

1. 模拟：取真值 $\theta\_0=2$（按黑板作业）； $U\_i\sim U(0,1)$， $X\_i=\theta\_0+\log(U\_i/(1-U\_i))$；或 $rlogis(n, location=\theta\_{0})$。
2. 似然方程： $Z\_n(\theta)=\Sigma(2p\_i(\theta)-1)=0$（即 $\Sigma p\_i=n/2$）， $p\_i=F\_\theta(X\_i)$；严格凹保证唯一根。
3. Newton： $\theta\_{k+1}=\theta\_k-Z\_n(\theta\_k)/\ell''\_n(\theta\_k)$；初值中位数；收敛判据 $|\Delta|<10^{-8}$。
4. 一致性： ${\hat{\theta}}\_n\to\_P \theta\_0$（MLE 一致性；模拟 n=500→1000 波动变小）；可用大数律验证方程。
5. 渐近正态：固定 n 重复 N 次（如 n=500/1000，N=10^4），直方图与 $N(\theta\_0,3/n)$ 比较；标准化 $\sqrt{n/3}({\hat{\theta}}-\theta\_0)$ 应与 `N(0,1)` 吻合；均值≈θ0，标准差≈√(3/n)。说明 MLE 渐近无偏、渐近正态、渐近有效（达到 CRLB）。

**模拟代码要点（R/MATLAB）**：R 用 `rlogis`、`optimize`/`uniroot` 对照 Newton；画 `hist` 叠加 $dnorm(mean=\theta\_{0}, sd=sqrt(3/n))$。考试不考代码，但会问“如何验证三条渐近性质”。

---

## 17. 自测（答案要点）

1. 推导 Beta-Bernoulli 后验均值与 MAP；后验预测概率。
2. 推导 Gamma-Poisson 后验（注意率参数）；给数据求后验均值与预测均值。
3. 正态-正态：先验 `N(0,4)`， $n=9$， ${\bar{x}}=2$， $\sigma=2$；求后验均值、方差。
4. 分别说明平方/绝对/0–1 损失下贝叶斯估计；后验偏态时三者关系。
5. 可信区间与置信区间的本质区别。
6. 写 KDE 偏差、方差、MSE 主项；求最优 h 阶；解释 h 过大过小。
7. 写 NW 估计；与 KDE 的偏差/方差公式差在哪。
8. 写密度 CV 与回归 CV 公式；证明 $E\lbrack CV\_f\rbrack =MISE-\int f^{2}$。
9. 一元回归：给 $n=5, S\_{\mathrm{xx}}=10, {\hat{\beta}}=5.4, RSS=68.4$，求 $s^{2}$、 $SE({\hat{\beta}})$、t 检验、95% CI。
10. 多元回归： ${\hat{\beta}}$ 分布、 $RSS/\sigma^{2}$ 分布；自由度 $n-p$。
11. Logistic：求 score/Hessian、证明唯一 MLE；Fisher 信息 1/3；渐近分布；Newton 公式。

### 答案要点

1. 后验 $Beta(\alpha+s,\beta+n-s)$；均值 $(\alpha+s)/(\alpha+\beta+n)$；MAP $(\alpha+s-1)/(\alpha+\beta+n-2)$（ $\alpha,\beta>1$）；预测 $E\lbrack \theta|x\rbrack =(\alpha+s)/(\alpha+\beta+n)$。
2. 后验 $Gamma(\alpha+s, rate \beta+n)$；均值 $(\alpha+s)/(\beta+n)$；预测均值相同。
3. 精度： $w\_0=1/4$， $w\_x=9/4=2.25$， $w=2.5$， $\mu\_n=(0\cdot0.25+2\cdot2.25)/2.5=1.8$， $\tau\_n^{2}=0.4$。
4. 均值/中位数/MAP；偏态时三者不同（右偏：MAP<中位数<均值 常见；左偏相反；无必然排序但通常）。
5. 概率解释不同：置信区间是样本重复下的频率覆盖；可信区间是给定数据下的后验概率。
6. $Bias=(h^{2}/2)\mu\_{2f}''$， $\operatorname{Var}=fR/(nh)$， $MSE\approx C h^{4}+D/(nh)$， $h\_{\mathrm{opt}}∝n^{-1/5}$；h 小方差大，h 大偏差大。
7. ${\hat{m}}=\Sigma K Y/\Sigma K$；KDE 偏差 $(h^{2}/2)\mu\_{2f}''$；NW 偏差 $(h^{2}/2)\mu\_2\lbrack m''+2m'g'/g\rbrack$；NW 方差 $\sigma^{2}R/(nhg)$。
8. 见 §8；代 `E[CV]` 展开得 $MISE-\int f^{2}$。
9. $s^{2}=22.8, s\approx4.775, SE=1.510, t=3.576>3.182$ 拒绝；CI `(0.595,10.205)`。
10. ${\hat{\beta}}\sim N\_p(\beta,\sigma^{2}(X^{T}X)^{-1})$； $RSS/\sigma^{2}\sim \chi^{2}(n-p)$；s²=RSS/(n−p)。
11. 见 §14–15。
