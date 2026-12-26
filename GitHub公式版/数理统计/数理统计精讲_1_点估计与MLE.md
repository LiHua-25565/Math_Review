# 数理统计精讲（一）：极大似然、Fisher 信息与似然检验

> **对应课件**：`chapter6_mle_beamer_cs_revised.pdf`、`chapter6_4_multiparameter_short.pdf`、`chapter6_tests_interval_v10.pdf`。
> **教材**：Hogg–McKean–Craig, \*Introduction to Mathematical Statistics\* (8e) 第 6 章。
> **约定**： $\theta$ 可为向量； $f\_\theta(x)$ 为单个观测密度/概率； $\ell\_n(\theta)=\log\prod\_{i=1}^n f\_\theta(x\_i)$（自然对数）； $s\_\theta(x)=\partial\_\theta \log f\_\theta(x)$。

---

## 0. 本章地图

```
MLE：ℓ_n(θ) 最大化
  ├─ 似然方程 ℓ′_n(θ)=0（必要非充分，要查全局/边界/二阶导）
  ├─ 不变性：g(θ) 的 MLE = g(θ̂)
  └─ 大样本三件套：O_P / Slutsky / Delta 方法

单个参数：
  score s_θ, Fisher 信息 I(θ)=E[s²]=−E[ℓ″]
  → CRLB：无偏估计方差下界 1/(nI)；达到者=有效估计
  → MLE 渐近正态：√n(θ̂−θ)→N(0,1/I)，达到 CRLB 渐近

多个参数：
  score 向量、信息矩阵 I(θ)、矩阵 CRLB（用 I⁻¹ 的对角元！）
  → 联合渐近正态 N_p(0, I⁻¹)

约束检验（区间原假设 H0: θ∈[a,b]）：
  约束 MLE（投影）、LR、Wald、Score
  → 边界 ½χ² 极限；临界值 z_{1−α}²；三个统计量渐近等价
```

---

## 1. 极大似然估计（MLE）

### 1.1 定义与基本事实

- **似然函数**：样本联合密度视为 θ 的函数 $L\_n(\theta)=\prod\_{i=1}^n f\_\theta(x\_i)$；**对数似然** $\ell\_n(\theta)=\sum \log f\_\theta(x\_i)$（最大化 ℓ 等价于最大化 L，因 log 单调增；且数值更稳）。
- **MLE**： ${\hat{\theta}}\_n \in argmax\_\theta \ell\_n(\theta)$。
- **Score**： $s\_\theta(x)=\partial\_\theta \log f\_\theta(x)$（单观测），样本 score $U\_n(\theta)=\ell'\_n(\theta)=\sum\_i s\_\theta(x\_i)$。内部可微最大点满足**似然方程** $U\_n({\hat{\theta}})=0$。
  - 注意： $U\_n({\hat{\theta}})=0$ 只是必要条件（若 θ̂ 在边界、或 ℓ 不可微则不适用；如 $U(0,\theta)$ 的 MLE 是 $X\_{n}$，靠边界/单调性求）。
  - 若 ℓ 严格凹（如指数族、Logistic），驻点即全局最大。
- **不变性（定理 6.1.2）**：若 ${\hat{\theta}}$ 是 θ 的 MLE， $\eta=g(\theta)$（g 不必一一），则 ${\hat{\eta}}=g({\hat{\theta}})$ 是 η 的 MLE（若 η 的最大值存在；按定义 $\sup L\_\eta$）。
- **模型识别（R0）**：不同 θ 给出不同分布；否则 MLE/信息不可定义。

### 1.2 必背的 MLE 例子

| 模型（i.i.d.） | 密度 / 概率 | MLE | 备注 |
|---|---|---|---|
| `Bernoulli(p)` | $p^x(1-p)^{1-x}$ | ${\hat{p}} = {\bar{X}}$ | $\ell=s \log p +(n-s)\log(1-p)$，得分方程 $s/p-(n-s)/(1-p)=0$ |
| $Poisson(\lambda)$ | $e^{-\lambda}\lambda^x/x!$ | ${\hat{\lambda}} = {\bar{X}}$ | 得分 $-n+\Sigma x\_i/\lambda=0$ |
| $N(\mu,\sigma^{2})$，μ、σ² 未知 | 正态 | ${\hat{\mu}} = {\bar{X}}$， ${\hat{\sigma}}^{2} = (1/n)\sum(x\_i-{\bar{X}})^{2}$ | MLE 的 ${\hat{\sigma}}^{2}$ 有偏；无偏用 $S^{2}=1/(n-1)\sum(x\_i-{\bar{X}})^{2}$ |
| $N(\mu,\sigma^{2})$，σ² 已知 | 位置 | ${\hat{\mu}} = {\bar{X}}$ | $\sigma^{2}$ 已知时用 ${\bar{X}}$，也是 UMVUE |
| 指数（均值 θ/率 θ） | $f=(1/\theta)e^{-x/\theta}$ | ${\hat{\theta}} = {\bar{X}}$ | 率参数 λ=1/θ 时 ${\hat{\lambda}}=1/{\bar{X}}$ |
| 指数（率 λ） | $\lambda e^{-\lambda x}$ | ${\hat{\lambda}} = 1/{\bar{X}}$ | 由不变性 |
| $Beta(\theta,1)$ | $\theta x^{\theta-1}, 0<x<1$ | ${\hat{\theta}} = -n/\sum\log x\_i$ | 得分 $n/\theta+\Sigma\ln x\_i=0$ |
| $U(0,\theta)$ | 均匀 | ${\hat{\theta}} = X\_{n}=\max X\_i$ | 边界最大；不是导数法 |
| $Uniform(\theta,2\theta)$ 等 | 均匀 | 依赖 $X\_{1},X\_{n}$ | 求 $L=\theta^{-n}$ 的可行范围最大值 |
| 平移均匀/位置族 | — | 常是次序统计量 | 画 support 讨论参数范围 |
| `Logistic` 位置 | 见精讲（三） | 数值解（严格凹，唯一） | $I(\theta)=1/3$ |
| $Laplace(0,\beta)$ | 双指数 | ${\hat{\beta}} = (1/n)\sum\vert x\_i\vert$（若 θ=0 已知） | 不可微处需单独看 |
| `Double exponential` 位置 | — | 样本中位数 | 不可微，似然方程不适用 |

**计算模板（连续 i.i.d.）**：

1. 写出联合密度 $\prod f\_\theta(x\_i)$（注意示性函数/support 是否含 θ）；
2. 取对数 $\ell\_n(\theta)$；
3. 求导（或分情况讨论边界）；
4. 解方程、验二阶导数/端点；
5. 用不变性得 $g(\theta)$ 的 MLE。

**不可微例（必须会）**： $X\_i\sim U(0,\theta)$：

$$L_n(\theta)=\theta^{-n}\cdot1\{ \theta \ge X_{n} \} \quad \text{（还需} X_{1}\ge0 \text{）}$$


θ 越小 L 越大，但必须 $\theta\ge X\_{n}$，故 ${\hat{\theta}} = X\_{n}$。其期望 $E X\_{n}= n\theta/(n+1)$，有偏；无偏修正 $(n+1)X\_{n}/n$（见精讲二）。

### 1.3 大样本工具（非坐标化速查）

- $O\_P(1)$：随机序列依概率有界（任给 ε 存在 M 使 $P(|X\_n|>M)<\epsilon$）； $o\_P(1)$： $\to\_P 0$。
  - $\to\_D$ ⇒ $O\_P(1)$； $\to\_P$ ⇒ $O\_P(1)$； $O\_P(1)\cdot o\_P(1)=o\_P(1)$。
- **Slutsky（定理）**： $X\_n\to\_D X$， $A\_n\to\_P a$， $B\_n\to\_P b$ ⇒

$$A_n + B_n X_n \to_D a + bX .$$


用途：把 $\sqrt{n}({\hat{\theta}}-\theta)$ 写成“ $-\lbrack \ell''\_n(\theta)/n\rbrack ^{-1} \cdot \lbrack \ell'\_n(\theta)/\sqrt{n}\rbrack$”，分别求依概率极限与分布极限后拼起来。

- **Delta 方法（一维）**： $\sqrt{n}(T\_n-\theta)\to\_D N(0,\sigma^{2})$，g 在 θ 可微且 $g'(\theta)\ne0$，则

$$\sqrt{n}(g(T_n)-g(\theta)) \to_D N(0, \lbrack g'(\theta)\rbrack ^{2}\cdot\sigma^{2}) .$$


证明：一阶 Taylor $g(T\_n)=g(\theta)+g'(\theta)(T\_n-\theta)+o\_P(|T\_n-\theta|)$，用 Slutsky。
  - 例（Bernoulli logit）： $\sqrt{n}(\log({\hat{p}}/(1-{\hat{p}}))-\log(p/(1-p)))\to\_D N(0, 1/\lbrack p(1-p)\rbrack )$（ $g'(p)=1/\lbrack p(1-p)\rbrack$， $\sigma^{2}=p(1-p)$）。
- **Delta（多参数）**： $\sqrt{n}({\hat{\theta}}-\theta)\to\_D N\_p(0,\Sigma)$，g: $R^p$→ $R^q$ 可微 ⇒

$$\sqrt{n}(g({\hat{\theta}})-g(\theta)) \to_D N_q(0, \nabla g(\theta)^{T} \Sigma \nabla g(\theta)) .$$


特别 $g(\theta)=c^{T}\theta$（线性）：方差 $c^{T}\Sigma c$；正态/信息矩阵中 $\Sigma=I(\theta)^{-1}$。

---

## 2. Fisher 信息与 Cramér–Rao 下界

### 2.1 正则条件（R0–R4，知道含义）

- 支撑集不依赖 θ（否则积分号下求导可能失效）；
- 参数内点（开区间）； $f\_\theta(x)>0$ 于支撑；
- 关于 θ 二次可微，积分与求导可交换（控制收敛等）。

在正则条件下：

$$E_\theta\lbrack s_\theta(X)\rbrack  = 0 ,$$


证明： $\int f\_\theta=1$ 对 θ 求导： $\int\partial\_\theta f\_\theta = \int f\_\theta\cdot\partial\_\theta \log f\_\theta = E\lbrack s\_\theta\rbrack =0$。

再对 θ 求导：

$$0 = \partial_\theta E\lbrack s_\theta\rbrack  = E\lbrack \partial_\theta s_\theta\rbrack  + E\lbrack s_\theta^{2}\rbrack  \quad \Rightarrow \quad I(\theta):=E\lbrack s_\theta^{2}\rbrack =-E\lbrack \partial_\theta^{2} \log f_\theta\rbrack  .$$


**Fisher 信息（单观测）**：

$$I(\theta) = E_\theta\lbrack s_\theta(X)^{2}\rbrack  = \operatorname{Var}_\theta(s_\theta(X)) = -E_\theta\lbrack \ell''(X;\theta)\rbrack  .$$


n 个 i.i.d. 样本： $I\_n(\theta)=nI(\theta)$， $U\_n=\ell'\_n$ 满足 $E U\_n=0$、 $\operatorname{Var} U\_n=nI(\theta)$， $E\lbrack -\ell''\_n\rbrack =nI(\theta)$。

### 2.2 常见 Fisher 信息（必背）

| 分布 | 参数 | $I(\theta)$ |
|---|---|---|
| `Bernoulli(p)` | p | $1/\lbrack p(1-p)\rbrack$ |
| $Poisson(\lambda)$ | λ | $1/\lambda$ |
| $N(\mu,\sigma^{2})$ | μ（σ² 已知） | $1/\sigma^{2}$ |
| $N(\mu,\sigma^{2})$ | σ²（μ 已知） | $1/(2\sigma^{4})$ |
| $N(\mu,\sigma^{2})$ | (μ,σ²) 联合 | $\operatorname{diag}(1/\sigma^{2}, 1/(2\sigma^{4}))$ |
| $Exp(mean \theta)$ | θ | $1/\theta^{2}$ |
| $Exp(rate \lambda)$ | λ | $1/\lambda^{2}$ |
| $Beta(\theta,1)$ | θ | $1/\theta^{2}$ |
| $Logistic(\text{位置} \theta)$ | θ | `1/3` |
| $U(0,\theta)$ | θ | 正则条件不成立（支撑依赖 θ），不能用 CRLB 公式！ |

**算例**：Bernoulli

$$\begin{gathered}
\ell(\theta)=x \ln \theta+(1-x)\ln(1-\theta) , \\
s_\theta(x)=x/\theta-(1-x)/(1-\theta)=(x-\theta)/\lbrack \theta(1-\theta)\rbrack  , \\
I(\theta)=\operatorname{Var}(X)/\lbrack \theta^{2}(1-\theta)^{2}\rbrack =\theta(1-\theta)/\lbrack \theta^{2}(1-\theta)^{2}\rbrack =1/\lbrack \theta(1-\theta)\rbrack  .
\end{gathered}$$


### 2.3 Cramér–Rao 不等式（定理 6.2.1）

设 $X\_1,\ldots,X\_n$ i.i.d.，正则； $Y=u(X\_1,\ldots,X\_n)$ 是统计量， $E\_\theta\lbrack Y\rbrack =k(\theta)$ 可导， $E Y^{2}<\infty$。则

$$\operatorname{Var}_\theta(Y) \ge \lbrack k'(\theta)\rbrack ^{2} / (n I(\theta)) .$$


无偏时 $k(\theta)=\theta$：

$$\operatorname{Var}_\theta(Y) \ge 1 / (n I(\theta)) .$$


**证明（一维）**：

- $E\lbrack Y\rbrack =\int\ldots\int u(x^n) \prod f\_\theta(x\_i) dx^n$，两边对 θ 求导（正则性保证可交换）：

$$k'(\theta) = \int u \cdot (\sum_i s_\theta(x_i)) \prod f_\theta dx = E\lbrack Y\cdot U_n(\theta)\rbrack  .$$


而 $E U\_n=0$，故 $\operatorname{Cov}(Y,U\_n)=E\lbrack Y U\_n\rbrack -E Y\cdot0=k'(\theta)$。
- 由 Cauchy–Schwarz：

$$(k'(\theta))^{2} = \operatorname{Cov}(Y,U_n)^{2} \le \operatorname{Var}(Y)\cdot\operatorname{Var}(U_n)=\operatorname{Var}(Y)\cdot nI(\theta) .$$


- 得 $\operatorname{Var}(Y)\ge(k')^{2}/(nI)$。

**等号条件**： $Y-k(\theta)$ 与 $U\_n$ 完全线性相关（Cauchy–Schwarz 取等）： $Y-k(\theta)=c(\theta)U\_n$ a.s.，等价于分布为指数族（ $\prod f\_\theta(x\_i)$ 是指数族）时才有可能。**若一个无偏估计达到 CRLB，则它就是 UMVUE**；但 UMVUE 不一定能达到 CRLB。

**效率**：无偏估计 `Y` 的 $e(Y)=CRLB/\operatorname{Var}(Y)\in\lbrack 0,1\rbrack$（`Y` 达到下界时 $e=1$，称**有效**）。

### 2.4 MLE 渐近正态（定理 6.2.2，必考陈述+证明思路）

在正则条件（另加 R5： $f\_\theta$ 两次可微、积分可交换等）下， ${\hat{\theta}}\_n$ 是似然方程的一致解且 $0<I(\theta)<\infty$，则

$$\sqrt{n} ({\hat{\theta}}_n - \theta) \to_D N( 0, 1/I(\theta) ) ,$$


即 ${\hat{\theta}}\_n \approx N(\theta, 1/(nI(\theta)))$。MLE 是**渐近有效**的（渐近方差 = CRLB 的 1/n 项）。

**证明四行**：将 $\ell'\_n({\hat{\theta}})=0$ 在真值 θ 处 Taylor 展开（中值点 ${\tilde{\theta}}$ 在 θ 与 θ̂ 之间）：

$$\begin{gathered}
0 = \ell'_n({\hat{\theta}}) = \ell'_n(\theta) + \ell''_n({\tilde{\theta}})({\hat{\theta}}-\theta) \\
\Rightarrow \sqrt{n}({\hat{\theta}}-\theta) = - \lbrack  \ell'_n(\theta)/\sqrt{n} \rbrack  / \lbrack  \ell''_n({\tilde{\theta}})/n \rbrack  .
\end{gathered}$$


- CLT： $\ell'\_n(\theta)/\sqrt{n} = (1/\sqrt{n})\sum s\_\theta(X\_i) \to\_D N(0,I(\theta))$；
- 大数律： $-\ell''\_n({\tilde{\theta}})/n = -(1/n)\sum\partial^{2} \log f\_{\tilde{\theta}}(X\_i) \to\_P I(\theta)$（需 θ̂ 一致性/连续）；
- Slutsky： $\sqrt{n}({\hat{\theta}}-\theta)\to\_D N(0,1/I(\theta)) / 1 = N(0,1/I(\theta))$。

**渐近置信区间**（ ${\hat{\theta}}$ 一致）：

$${\hat{\theta}} \pm z_{1-\alpha/2} / \sqrt{ n\cdot I({\hat{\theta}}) } .$$


（若参数变换 $g(\theta)$，用 Delta 或直接代入；如 Beta(θ,1)： ${\hat{\theta}}\approx N(\theta,\theta^{2}/n)$，区间 ${\hat{\theta}}\pm z\_{1-\alpha/2}{\hat{\theta}}/\sqrt{n}$。）

---

## 3. 多参数情形（`chapter6_4_multiparameter_short.pdf`）

### 3.1 信息矩阵与矩阵 CRLB

参数 $\theta=(\theta\_1,\ldots,\theta\_p)^{T}$；score 向量

$$\begin{gathered}
S_\theta(X)=\nabla_\theta \log f_\theta(X) = (\partial_{\theta_1}\log f,\ldots,\partial_{\theta_p}\log f)^{T} , \\
E_\theta\lbrack S_\theta\rbrack =0 .
\end{gathered}$$


**Fisher 信息矩阵**（单观测）：

$$I(\theta) = E_\theta\lbrack S_\theta S_\theta^{T}\rbrack  = -E_\theta\lbrack  \nabla^{2}_\theta \log f_\theta(X) \rbrack  .$$


n 个样本： $U\_n=\Sigma S\_\theta(X\_i)$， $\operatorname{Cov}(U\_n)=nI(\theta)$。

**矩阵 CRLB**： $T=T(X\_1,\ldots,X\_n)$ 是 $E T=\theta$ 的无偏向量估计，`Cov(T)` 有限，则

$$\operatorname{Cov}(T) \succcurlyeq (1/n)\cdot I(\theta)^{-1} ,$$


即对任意非零向量 $c\in R^p$： $\operatorname{Var}(c^{T}T) \ge (1/n)c^{T} I(\theta)^{-1} c$；特别

$$\operatorname{Var}(T_j) \ge (1/n)\cdot(I(\theta)^{-1})_{jj} \quad \text{（注意：不是} 1/(n I_{jj}) \text{！）}$$


**证明（矩阵 C-S）**：令 $T-\theta$ 与 $U\_n$； $\operatorname{Cov}(T,U\_n)=E\lbrack (T-\theta)U\_n^{T}\rbrack =\nabla\_\theta E\lbrack T\rbrack ^{T} = I\_p$（对每行求导得到）。考虑联合协方差矩阵

$$\begin{gathered}
\operatorname{Cov}(\lbrack \lbrack T\rbrack ,\lbrack U_n\rbrack \rbrack ) = \lbrack \lbrack  \operatorname{Cov}(T), I_p \rbrack , \\
\lbrack  I_p, \quad n I(\theta) \rbrack \rbrack  \succcurlyeq 0 .
\end{gathered}$$


其 Schur 补 $\operatorname{Cov}(T) - I\_p (nI)^{-1} I\_p \succcurlyeq 0$，故 $\operatorname{Cov}(T) \succcurlyeq (1/n) I(\theta)^{-1}$。

**等号条件**： $T-\theta$ 是 $U\_n$ 的线性函数（指数族），如 $T={\hat{\theta}}$ 且指数族。

### 3.2 正态模型（μ, v）的完整例子（必考）

$X\_i \sim \quad N(\mu,v)$ i.i.d.， $\theta=(\mu,v)$， $v=\sigma^{2}>0$。

单个观测对数密度：

$$\log f(x;\mu,v) = -\tfrac{1}{2}\log(2\pi) - \tfrac{1}{2}\log v - (x-\mu)^{2}/(2v) .$$


Score：

$$\begin{gathered}
\partial_\mu \log f = (x-\mu)/v , \\
\partial_v \log f = -1/(2v) + (x-\mu)^{2}/(2v^{2}) .
\end{gathered}$$


二阶导：

$$\begin{gathered}
\partial^{2}_{\mu\mu} \log f = -1/v , \\
\partial^{2}_{\mu v} \log f = -(x-\mu)/v^{2} , \quad \text{（期望} 0\text{）} \\
\partial^{2}_{vv} \log f = 1/(2v^{2}) - (x-\mu)^{2}/v^{3} .
\end{gathered}$$


故

$$\begin{gathered}
I(\mu,v) = E\lbrack -\nabla^{2} \log f\rbrack  = \operatorname{diag}( 1/v , 1/(2v^{2}) ) , \\
I^{-1} = \operatorname{diag}( v , 2v^{2} ) .
\end{gathered}$$


CRLB：

$$\operatorname{Var}({\hat{\mu}}) \ge v/n , \quad \operatorname{Var}({\hat{v}}) \ge 2v^{2}/n .$$


- ${\bar{X}}$ 无偏且 $\operatorname{Var}({\bar{X}})=v/n$ 达到下界（无论 v 是否已知）。
- 无偏样本方差 $S^{2}=1/(n-1)\sum(X\_i-{\bar{X}})^{2}$ 的方差为 $2v^{2}/(n-1) > 2v^{2}/n$，不达到有限样本 CRLB；但它渐近达到（ $\approx2v^{2}/n$），且是 UMVUE。
- MLE ${\hat{v}}=(1/n)\sum(X\_i-{\bar{X}})^{2}$ 有偏（期望 $(n-1)v/n$），但渐近无偏、渐近有效。
- 联合渐近正态（MLE）：

$$\sqrt{n} ( ({\bar{X}}, {\hat{v}}) - (\mu,v) ) \to_D N_2(0, \operatorname{diag}(v,2v^{2})) .$$


### 3.3 多参数 Delta 与线性组合

$\sqrt{n}({\hat{\theta}}-\theta)\to\_D N\_p(0,I^{-1})$；若 $g(\theta)$ 可微， $\nabla g$ 为 p×1：

$$\sqrt{n}(g({\hat{\theta}})-g(\theta)) \to_D N(0, \nabla g^{T} I^{-1} \nabla g) .$$


例： $g(\mu,v)=\mu+v$， $\nabla g=(1,1)$ ⇒ 渐近方差 $(1,1) \operatorname{diag}(v,2v^{2}) (1,1)^{T} = v+2v^{2}$。考试中若给 $I=\lbrack \lbrack a,c\rbrack ,\lbrack c,b\rbrack \rbrack$，先求逆 $I^{-1}=(1/(ab-c^{2}))\lbrack \lbrack b,-c\rbrack ,\lbrack -c,a\rbrack \rbrack$，再算 $c^{T} I^{-1} c$；非对角项相关时不能把方差相加（除非协方差为 0）。

### 3.4 多参数常见题型

1. 写 score 向量、求 $I(\theta)$ 与逆；写矩阵 CRLB 并说明下界用 $(I^{-1})\_{jj}$。
2. 正态/多项/二元正态的两参数信息矩阵。
3. 用 Delta 求函数 $g(\theta)$ 的渐近分布与区间。
4. 判断某个估计是否有效（比较 `Cov(T)` 与 $(1/n)I^{-1}$）。

---

## 4. 区间原假设的似然比检验（课件特色，必考）

> 通常的 $H\_0: \theta=\theta\_0$ 下 $T\_{\mathrm{LR}}\to\chi^{2}\_1$；但若原假设是**区间** $\theta\in\lbrack a,b\rbrack$，边界处极限为“半 χ²”型！这是本课程反复强调的点。

### 4.1 设定与三个统计量

以指数模型 $X\_i\sim Exp(mean \theta)$（密度 $(1/\theta)e^{-x/\theta}$）为例， ${\hat{\theta}}={\bar{X}}\_n$， $I(\theta)=1/\theta^{2}$。

**原假设** $H\_0: \theta\in\lbrack a,b\rbrack$，备择 $H\_1: \theta\notin\lbrack a,b\rbrack$。

**约束 MLE**：

$${\tilde{\theta}}_n = clip({\bar{X}}_n, \lbrack a,b\rbrack ) = \{ a, {\bar{X}}_n<a; {\bar{X}}_n, a\le{\bar{X}}_n\le b; b, {\bar{X}}_n>b \} .$$


- 一般模型：约束 MLE 是在 $\ell\_n(\theta)$ 的凹性下把无约束最大值投影到区间（指数模型恰好是投影；一般用约束优化）。

**似然比统计量**：

$$\begin{gathered}
\Lambda_n = \sup_{\theta\in\lbrack a,b\rbrack } L_n(\theta) / \sup_\theta L_n(\theta) = L_n({\tilde{\theta}}_n)/L_n({\hat{\theta}}_n) \le 1 , \\
T_{LR,n} = -2 \log \Lambda_n = 2\lbrack  \ell_n({\hat{\theta}}_n) - \ell_n({\tilde{\theta}}_n) \rbrack  \ge 0 .
\end{gathered}$$


对指数模型，记 $h(t)=t-1-\log t \ge 0$（ $h(1)=0$）：

- ${\bar{X}}\_n<a$： $T\_{LR}=2n\cdot h({\bar{X}}\_n/a)$，其中 $h(t)=t-1-\log t$（注意取比值 ${\bar{X}}\_n/a$）；
- ${\bar{X}}\_n>b$： $T\_{LR}=2n\cdot h({\bar{X}}\_n/b)$；
- $a\le{\bar{X}}\_n\le b$： $T=0$。

（验算： ${\bar{x}}<a$ 时 $\ell\_n({\bar{x}})-\ell\_n(a)=n\lbrack \ln(a/{\bar{x}})-1+{\bar{x}}/a\rbrack =n\lbrack {\bar{x}}/a-1-\ln({\bar{x}}/a)\rbrack =n h({\bar{x}}/a)$。）

**Wald 统计量**：

$$\begin{gathered}
T_{W,n} = n I({\hat{\theta}}_n)\cdot({\hat{\theta}}_n - {\tilde{\theta}}_n)^{2} \\
= n\cdot({\bar{X}}_n-{\tilde{\theta}}_n)^{2} / {\bar{X}}_n^{2} .
\end{gathered}$$


**Score 统计量**：

$$\begin{gathered}
T_{S,n} = U_n({\tilde{\theta}}_n)^{2} / \lbrack  n I({\tilde{\theta}}_n) \rbrack \text{，} \\
\text{（指数模型} U_n(\theta)=n({\bar{X}}_n-\theta)/\theta^{2}\text{，}I=1/\theta^{2}\text{）}
\end{gathered}$$


- ${\bar{X}}<a$： ${\tilde{\theta}}=a$， $T\_S = n({\bar{X}}-a)^{2}/a^{2}$；
- ${\bar{X}}>b$： $T\_S = n({\bar{X}}-b)^{2}/b^{2}$；
- 区间内： $U\_n({\bar{X}})=0$， $T\_S=0$。

### 4.2 边界极限与临界值（核心）

在 $\theta=a$（左边界）：

$$\sqrt{n}({\bar{X}}_n-a)/a \to_D Z \sim \quad N(0,1) ,$$


因为指数 $\operatorname{Var}(X)=a^{2}$，由 CLT。将 $T\_{LR}$ 在 1 附近展开： $h(1+u)=u^{2}/2+O(u^{3})$，所以当 ${\bar{X}}\_n<a$（即 $Z<0$）时 $T\_{LR}=2n h({\bar{X}}/a)\approx n({\bar{X}}-a)^{2}/a^{2}=Z^{2}$。故

$$\theta=a: T_{LR,n} , T_{W,n} , T_{S,n} \to_D Z^{2}\cdot1\{Z<0\} .$$


同理 $\theta=b$：

$$\to_D Z^{2}\cdot1\{Z>0\} .$$


若 $a<\theta<b$（内点）：

$${\bar{X}}_n \in (a,b) \text{以概率}\to1 \Rightarrow T_{LR}=T_W=T_S=0 \text{（依概率）}.$$


**尾概率与临界值**：对 $T=Z^{2}1\lbrace Z<0\rbrace$，

$$P(T>c) = P(Z<-\sqrt{c}) = 1-\Phi(\sqrt{c}) .$$


令 $=\alpha$： $\sqrt{c}=z\_{1-\alpha}$，故

$$c_\alpha = z_{1-\alpha}^{2} ,$$


且因 $\tfrac{1}{2}P(\chi^{2}\_1>c)=P(Z>\sqrt{c})=\alpha$，也可写 $c\_\alpha = \chi^{2}\_{1,1-2\alpha}$。

- 拒绝域： ${\bar{X}}<a$ 且 $2n h({\bar{X}}/a) > c\_\alpha$，或 ${\bar{X}}>b$ 且 $2n h({\bar{X}}/b)>c\_\alpha$。
- 渐近等价形式（用标准化）： $\sqrt{n}({\bar{X}}-a)/a < -z\_{1-\alpha}$ 或 $\sqrt{n}({\bar{X}}-b)/b > z\_{1-\alpha}$。
- **直观解释**：若真实 θ 在边界 a， ${\bar{X}}$ 有一半概率小于 a（有信号 $T>0$），一半概率落在区间内（ $T=0$），所以拒绝域只取 χ² 分布的“一半”尾部；用通常的 $\chi^{2}\_1$ 临界值会太保守/不准确。原假设为单点 θ=a 时则两侧都存在？单点原假设下 $({\hat{\theta}}-\theta)^{2}$ 两侧都计，极限 $Z^{2}\sim \chi^{2}\_1$，尾概率两边都算，所以临界 $\chi^{2}\_{1,\alpha}$（即 $z\_{1-\alpha/2}^{2}$）。对比记忆。

**渐近等价定理（定理 6.3.1）**：对任意 $\theta\in\lbrack a,b\rbrack$， $T\_{LR}-T\_W\to\_P 0$， $T\_W-T\_S\to\_P 0$；边界极限相同（ $Z^{2}1\lbrace Z<0\rbrace$ 或 $Z^{2}1\lbrace Z>0\rbrace$），内点均 →0。因此三者选哪个算统计量都可以（考试按题目要求）。

### 4.3 答题模板（区间原假设）

1. 写无约束 MLE ${\hat{\theta}}$ 与约束 MLE ${\tilde{\theta}}$（投影/约束优化）。
2. 写三个统计量公式（LR： $2(\ell({\hat{\theta}})-\ell({\tilde{\theta}}))$；Wald： $({\hat{\theta}}-{\tilde{\theta}})^{2}/se({\hat{\theta}})^{2}$；Score： $U\_n({\tilde{\theta}})^{2}/(nI({\tilde{\theta}}))$）。
3. 分析边界：在 $\theta=a$/ $\theta=b$ 用 CLT+Taylor 得 $Z^{2}\cdot1\lbrace \ldots\rbrace$；求尾概率 $\alpha=1-\Phi(\sqrt{c})$；给出临界 $z\_{1-\alpha}^{2}$。
4. 结论：拒绝域、p 值、渐近等价。

---

## 5. 高频易错点

1. **$\operatorname{Var}(T\_j)$ 下界用 $(I^{-1})\_{jj}$**，不是 $1/(n I\_{jj})$。
2. **MLE 不唯一/在边界**： $U(0,\theta)$ 不能令导数为 0；要点是 support 含 θ。
3. **$I\_n(\theta)=nI(\theta)$**：单个观测 vs n 个样本别混。
4. **CRLB 只适用于正则模型**： $U(0,\theta)$ 的支撑依赖 θ，不能用该公式（`I` 公式失效）；需要单独用其他方法。
5. **达到 CRLB ⇒ UMVUE**，反之不成立；无偏估计不一定达到下界。
6. **MLE 渐近有效 ≠ 有限样本无偏**：如正态 ${\hat{\sigma}}^{2}$ 有偏； $Exp(\theta)$ 的 MLE ${\bar{X}}$ 无偏但 `Exp(rate)` 的 MLE $1/{\bar{X}}$ 有偏。
7. **区间原假设边界是 $\tfrac{1}{2}\chi^{2}$**：临界 $z\_{1-\alpha}^{2}$（尾概率 $1-\Phi(\sqrt{c})$），不是 $\chi^{2}\_{1,\alpha}$；单点原假设才是常规 $\chi^{2}\_1$。
8. **Delta 方法**要求 $g'(\theta)\ne0$； $g'(\theta)=0$ 时一阶展开失效，需要高阶（考试一般不考）。
9. 写 $I(\theta)$ 时注意参数化： $Exp(mean \theta)$ 与 $Exp(rate \lambda)$ 的 `I` 都是 $1/\theta^{2}$ / $1/\lambda^{2}$（形式相同），但含义/得分不同；确信自己设的 θ。

---

## 6. 自测清单

1. 推导 Bernoulli、Poisson、Exp、Beta(θ,1) 的 MLE 与 Fisher 信息。
2. 证明 score 的均值为 0、 $I=E\lbrack s^{2}\rbrack =-E\lbrack \partial^{2}\log f\rbrack$。
3. 证明一维 CRLB；说明等号条件。
4. 用 Taylor+CLT+Slutsky 证明 MLE 渐近正态（写出每一步极限）。
5. 正态 (μ,v) 求信息矩阵、逆、矩阵 CRLB，比较 $S^{2}$ 与 MLE ${\hat{v}}$。
6. 写 Wald/Score/LR 三个区间检验统计量；证边界 $Z^{2}1\lbrace Z<0\rbrace$ 极限；求临界值。
7. 做一次 Delta： ${\hat{p}}$ 的 logit 渐近分布； $g(p)=p(1-p)$ 的渐近分布。
8. 判断：`T` 达到 CRLB 是否必为 UMVUE？反过来呢？
