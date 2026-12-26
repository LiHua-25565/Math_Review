# 数理统计精讲（二）：充分性、完备性与 UMVUE

> **对应课件**：`chapter7_1_2_sufficiency_v8.pdf`、`chapter7_3_1_rao_blackwell.pdf`、`chapter7_4_completeness.pdf`。
> **目标**：解决“如何在所有无偏估计中找方差最小者（UMVUE/MVUE）”这一章。主线只有三件武器：
> 因子分解（找充分）→ Rao–Blackwell（用条件期望改进）→ 完备性 + Lehmann–Scheffé（直接得到 UMVUE）。

---

## 0. 主线逻辑图

```
无偏估计 Y（E_θY=θ）
   │
   ├─ 充分统计量 U=f(X)（因子分解判据）
   │      │ Rao–Blackwell
   │      ▼
   │   φ(U)=E[Y|U] 仍无偏，且 Var(φ(U))≤Var(Y)  ⇒ 只需在“U 的函数”里找最优
   │
   ├─ 完备性：E_θ[h(U)]=0 ∀θ ⇒ h(U)=0 a.s.
   │
   └─ Lehmann–Scheffé：U 完备且充分时，
          无偏的 φ(U) 唯一且是 UMVUE！
```

---

## 1. 估计量的评价准则

- **无偏**： $E\_\theta\lbrack Y\rbrack =\theta$（ $Y=u(X\_1,\ldots,X\_n)$）。
- **均方误差**： $MSE\_\theta(Y)=E\_\theta\lbrack (Y-\theta)^{2}\rbrack  = \operatorname{Var}\_\theta(Y) + \lbrack Bias\_\theta(Y)\rbrack ^{2}$， $Bias=E\_\theta Y-\theta$。
  - 无偏时 MSE=Var，故“无偏 + 方差最小”是常见最优准则。
- **UMVUE（一致最小方差无偏估计）**：`Y*` 无偏，且对所有 $\theta, \text{所有无偏} Y$ 有 $\operatorname{Var}\_\theta(Y\ast )\le\operatorname{Var}\_\theta(Y)$。
  - 达到 CRLB 的无偏估计必为 UMVUE；反之 UMVUE 未必达到 CRLB。
- 存在性：不一定存在（需推导）；找法：先找完备充分统计量，再构造其无偏函数。

---

## 2. 充分统计量

### 2.1 定义

统计量 $U=u(X\_1,\ldots,X\_n)$ 是参数 θ 的**充分统计量**：给定 $U=u$ 后，样本的条件分布与 θ 无关。等价（离散）：

$$P_\theta( X_1=x_1,\ldots,X_n=x_n | U=u ) \text{与} \theta \text{无关} .$$


**直观**：U 已经把样本中关于 θ 的全部信息保留下来；知道 U 后，剩余样本的“随机性”不包含 θ 的信息（参数化模型中可用来重抽）。

### 2.2 判别：Neyman 因子分解定理（定理 7.2.1）

**定理**： $U=u(X)$ 是 θ 的充分统计量 ⇔ 样本联合密度可分解为

$$\prod_{i=1}^n f_\theta(x_i) = k_1( u(x) ; \theta ) \cdot k_2( x ) ,$$


其中 $k\_1$ 只通过 `u(x)` 依赖样本， $k\_2$ 与 θ 无关。

- 离散情形把密度换成概率，同式。
- 连续情形“几乎处处（对每个 θ）”成立；注意指示函数 `1{...}` 若含 θ 也要归到 $k\_1$ 或通过 `u` 表述。

**比值判据（等价）**：若存在 `U` 使

$$L_\theta(x) / g( U(x) ; \theta ) \text{与} \theta \text{无关，}$$


则 U 充分（就是因子分解的 $k\_1=g$、 $k\_2=$ 比值）。

### 2.3 典型充分统计量（必须会）

| 模型 | 充分统计量 | 因子分解要点 |
|---|---|---|
| `Bernoulli(p)` | $\sum X\_i$ | $p^{\sum x}(1-p)^{n-\sum x}$ |
| $Poisson(\lambda)$ | $\sum X\_i$ | $e^{-n\lambda} \lambda^{\sum x}/\prod x\_i!$ |
| $Exp(rate \lambda)$ | $\sum X\_i$ | $\lambda^n e^{-\lambda\sum x}$ |
| $N(\mu,\sigma^{2})$，σ² 已知 | ${\bar{X}}$（或 $\sum X\_i$） | $\exp(-(n(\mu-{\bar{x}})^{2}+\sum(x\_i-{\bar{x}})^{2})/(2\sigma^{2}))$ |
| $N(\mu,\sigma^{2})$，μ、σ² 未知 | $({\bar{X}}, \sum X\_i^{2})$（等价 $({\bar{X}}, S^{2})$） | $(\sigma^{2})^{-n/2}\exp(-\lbrack \sum x\_i^{2}-2\mu\sum x\_i+n\mu^{2}\rbrack /(2\sigma^{2}))$ |
| $U(0,\theta)$ | $X\_{n}=\max X\_i$ | $L=\theta^{-n}\cdot1\lbrace 0\le X\_{1}, X\_{n}\le\theta\rbrace$，示性函数含 θ 与 $X\_{n}$ |
| $U(\theta,\theta+1)$（平移） | $X\_{1}$（或 $X\_{n}$） | 需示性函数范围 |
| $U(\theta\_1,\theta\_2)$ | $(X\_{1},X\_{n})$ | 区间由两端决定 |
| 指数族 $f\_\theta(x)=\exp(\sum\eta\_j(\theta)T\_j(x)-A(\theta)+B(x))$ | $(\sum T\_1(X\_i),\ldots,\sum T\_p(X\_i))$ | 指数族标准结论 |
| 双参数 Gamma/Beta | 见指数族 | — |
| 截断分布/均匀类 | 次序统计量 | 画 support |

### 2.4 指数族的充分统计量（实用捷径）

若单观测密度可写为

$$f_\theta(x) = h(x)\cdot\exp( \sum_{j=1}^k \eta_j(\theta) T_j(x) - A(\theta) ) ,$$


则样本的**充分统计量**是 $(\sum\_i T\_1(X\_i),\ldots,\sum\_i T\_k(X\_i))$（当 $\eta\_j$ 提供参数维度且无退化时还是完备的；见 §4）。例如正态 $\theta=(\mu,v)$ 的 $T=(x, x^{2})$，对应 $(\sum x\_i,\sum x\_i^{2})$。

---

## 3. Rao–Blackwell 定理（定理 7.3.1）

**定理**：`U` 是 θ 的充分统计量，`Y` 是 θ 的无偏估计且 $E\_\theta\lbrack Y^{2}\rbrack <\infty$。令

$$\phi(U) = E_\theta\lbrack Y | U\rbrack  .$$


则：

1. $\phi(U)$ 是统计量（条件期望不依赖 θ，因 U 充分）；
2. $E\_\theta\lbrack \phi(U)\rbrack  = E\_\theta\lbrack Y\rbrack  = \theta$（无偏，全期望公式）；
3. $\operatorname{Var}\_\theta(\phi(U)) \le \operatorname{Var}\_\theta(Y)$，且除非 `Y` 几乎必然是 U 的函数，一般严格小。

**证明**：

- 全方差公式：

$$\begin{gathered}
\operatorname{Var}(Y) = E\lbrack  \operatorname{Var}(Y|U) \rbrack  + \operatorname{Var}( E\lbrack Y|U\rbrack  ) \\
= E\lbrack  \operatorname{Var}(Y|U) \rbrack  + \operatorname{Var}( \phi(U) )
\end{gathered}$$


第一项 $E\lbrack \operatorname{Var}(Y|U)\rbrack  \ge 0$，故 $\operatorname{Var}(\phi(U))\le\operatorname{Var}(Y)$；等号 ⇔ $\operatorname{Var}(Y|U)=0$ a.s. ⇔ Y 是 U 的确定性函数。

**用法**：给定一个粗糙的无偏估计 Y，对充分统计量条件化即可降方差。例：

- $X\_1$ 是 `Bernoulli(p)` 的无偏估计（ $E X\_1=p$）；对 $U=\sum X\_i$ 条件化：

$$E\lbrack X_1 | U=u\rbrack  = u/n \Rightarrow \phi(U)=U/n={\bar{X}} .$$


所以 ${\bar{X}}$ 比单个 $X\_1$ 方差小（ $p(1-p)/n$ vs $p(1-p)$）。
- 指数 $Exp(\theta)$： $X\_1$ 无偏； $E\lbrack X\_1|\sum X\rbrack =(\sum X)/n={\bar{X}}$。

**重要推论（定理 7.3.2）**：充分统计量的函数足以承载 MLE：若 `U` 充分，MLE ${\hat{\theta}}$（存在且唯一时）是 `U` 的函数（因为似然中只 $k\_1(U;\theta)$ 依赖 θ）。

---

## 4. 完备性

### 4.1 定义（定义 7.4.1）

统计量 `U`（分布族 $\lbrace P\_\theta\rbrace$）称**完备**：对任意不依赖 θ 的（可测）函数 `h`，只要 $E\_\theta|h(U)|<\infty$ 对 θ 成立，且

$$E_\theta\lbrack  h(U) \rbrack  = 0 \quad \forall\theta ,$$


就有 $P\_\theta( h(U)=0 )=1, \forall\theta$。

**含义**：`U` 的分布族足够“丰富”，没有任何非零函数能与所有 $P\_\theta$ 正交；这保证“无偏估计的唯一性”。

### 4.2 常见完备统计量与证明

**例 1（二项/Bernoulli）**： $U=\sum X\_i \sim \quad Bin(n,\theta)$ 完备。

证明：设 $E\_\theta h(U)=0 \forall\theta\in(0,1)$：

$$\sum_{u=0}^n h(u) C(n,u) \theta^u (1-\theta)^{n-u}=0 .$$


除以 $(1-\theta)^n$，令 $t=\theta/(1-\theta)\in(0,\infty)$：

$$\sum_{u=0}^n \lbrack h(u)C(n,u)\rbrack  t^u=0, \forall t>0 .$$


关于 t 的多项式恒为 0 ⇒ 各系数 $h(u)C(n,u)=0$ ⇒ $h(u)=0$（u=0,…,n）。

**例 2（Poisson）**： $U=\sum X\_i \sim \quad Poisson(n\lambda)$ 完备。设 $\sum h(u)e^{-n\lambda}(n\lambda)^u/u!=0$ ⇒ $\sum h(u)(n\lambda)^u/u!=0$ 关于 λ 幂级数恒等 ⇒ $h(u)=0$。

**例 3（指数族）**：若 $f\_\theta$ 是一参数指数族 $\exp(\eta(\theta)T(x)-A(\theta))h(x)$， $\eta(\theta)$ 的值域含开区间，则 $\sum T(X\_i)$ 完备（用拉普拉斯变换/幂级数恒等；了解）。

**例 4（正态）**： $({\bar{X}},S^{2})$ 对 $(\mu,\sigma^{2})$ 完备； ${\bar{X}}$ 对 μ（σ² 固定）完备； $\sum X\_i^{2}$ 对 σ²（μ=0 已知）完备。

**反例/辨析（非完备统计量）**：

- 取 $X\_1,X\_2\sim N(\theta,1)$ i.i.d.，统计量 $T=X\_1-X\_2\sim N(0,2)$，其分布与 θ 无关；令 $h(t)=t$，则 $E\_\theta\lbrack h(T)\rbrack =0$ 对一切 θ 成立，但 $h(T)=T\ne0$ a.e.，故 `T` 的分布族**不完备**（注意：`T` 也不是充分统计量）。
- $U(0,\theta)$ 的分布族本身完备：若 $\int\_0^\theta h(x)dx=0 \forall\theta$，对 θ 求导得 $h=0$ a.e.。所以 $X\_{n}$ 完备； $X\_1$ 也完备但不充分，不能单靠它给出 UMVUE。

### 4.3 完备性 + 无偏 ⇒ 唯一（命题 7.4.1）

若 `U` 完备， $\phi(U)$, $\psi(U)$ 都无偏（ $E\_\theta \phi(U)=E\_\theta \psi(U)=\theta$），则 $E\_\theta\lbrack \phi-\psi\rbrack =0 \forall\theta$ ⇒ $\phi(U)=\psi(U)$ a.s. 所以**完备统计量的无偏函数唯一**（不要求 U 充分）。

---

## 5. Lehmann–Scheffé 定理（定理 7.4.1）

**定理**：`U` 是 θ 的**完备充分统计量**；若 $\phi(U)$ 是 θ 的无偏估计（ $E\_\theta \phi(U)=\theta$，且二阶矩有限），则 $\phi(U)$ 是唯一的 UMVUE。

**证明**：设 `Y` 是任意无偏估计（二阶矩有限）。

1. 由 Rao–Blackwell， $E\lbrack Y|U\rbrack$ 无偏且 $\operatorname{Var}(E\lbrack Y|U\rbrack )\le\operatorname{Var}(Y)$；
2. $E\lbrack Y|U\rbrack$ 与 $\phi(U)$ 都是 U 的无偏函数，故 $E\_\theta\lbrack E\lbrack Y|U\rbrack -\phi(U)\rbrack =0 \forall\theta$；
3. 由 U 完备性， $E\lbrack Y|U\rbrack -\phi(U)=0$ a.s. ⇒ $E\lbrack Y|U\rbrack =\phi(U)$ a.s.；
4. 故 $\operatorname{Var}(\phi(U))\le\operatorname{Var}(Y)$ 对所有无偏 Y 成立；且若另一个 UMVUE，由唯一性也 p=φ。

**掌握要求**：会“找完备充分统计量 → 构造其无偏函数”。两个高频模型：

### 5.1 $U(0,\theta)$ 的 UMVUE

- $X\_{n}=\max X\_i$ 充分（因子分解： $L=\theta^{-n}\cdot1\lbrace 0\le X\_{1}, X\_{n}\le\theta\rbrace$）；
- $X\_{n}$ 完备：其密度 $f\_{X\_{n}}(y)=n y^{n-1}/\theta^n$， $0<y<\theta$。若函数 h 满足 $E\_\theta h(X\_{n})=0 \forall\theta$：

$$\int_0^\theta h(y)\cdot n y^{n-1}/\theta^n dy=0 \quad \Rightarrow \quad \int_0^\theta h(y)y^{n-1}dy=0 \forall\theta$$


对 θ 求导 ⇒ $h(\theta)\theta^{n-1}=0$ a.e. ⇒ h=0。
- 构造无偏函数： $E\lbrack X\_{n}\rbrack =n\theta/(n+1)$，所以

$$\phi(X_{n}) = (n+1)/n \cdot X_{n} \quad \text{无偏} \Rightarrow UMVUE .$$


- 方差： $\operatorname{Var}(X\_{n})= n\theta^{2}/((n+1)^{2}(n+2))$， $\operatorname{Var}(\phi)=\theta^{2}/(n(n+2))$。
- 比较： $2X\_1$ 无偏，方差 $4\operatorname{Var}(X\_1)=4\cdot\theta^{2}/12=\theta^{2}/3$；大于 $\theta^{2}/\lbrack n(n+2)\rbrack$（n≥2 时）；RB 会把 $2X\_1$ 变为 UMVUE（计算 $E\lbrack 2X\_1|X\_{n}\rbrack$ 得 $(n+1)X\_{n}/n$）。

### 5.2 指数分布（率 λ 或均值 θ）

- $X\_i\sim Exp(rate \lambda)$： $U=\sum X\_i$ 充分； $U\sim Gamma(n,\lambda)$， $E U=n/\lambda$。
  - 无偏： $\phi(U)=(n-1)/U$ 因为 $E\lbrack 1/U\rbrack  = \lambda/(n-1)$（ $U\sim Gamma(n,\lambda)$, $E\lbrack U^{-1}\rbrack =\lambda/(n-1)$）；
  - `U` 完备（Gamma 族完备）⇒ $(n-1)/\sum X\_i$ 是 UMVUE。
  - 注意 MLE 是 $n/\sum X\_i$（有偏）；UMVUE 与 MLE 不同。
- 均值参数 θ（密度 $(1/\theta)e^{-x/\theta}$）： ${\bar{X}}$ 无偏（且是充分完备统计量的函数）⇒ ${\bar{X}}$ 是 UMVUE；MLE 也是 ${\bar{X}}$。

### 5.3 正态模型

- $\sigma^{2}$ 已知，μ 未知： ${\bar{X}}$ 无偏； ${\bar{X}}$ 完备充分 ⇒ UMVUE，方差 $\sigma^{2}/n$ 达到 CRLB。
- μ、σ² 都未知： $({\bar{X}},S^{2})$ 完备充分； ${\bar{X}}$ 是 μ 的 UMVUE； $S^{2}=RSS/(n-1)$ 是 $\sigma^{2}$ 的 UMVUE（不能达到有限样 CRLB，但渐近达到）。
- 若 μ=0 已知、σ² 未知： $\sum X\_i^{2}$ 完备充分； ${\hat{\sigma}}^{2}\_{\mathrm{UMVUE}}=(1/n)\sum X\_i^{2}$（这里是 UMVUE，MLE 同，注意与样本方差区别）。
- 二项： $U=\Sigma X\_i$ 完备充分； ${\bar{X}}=U/n$ 是 p 的 UMVUE。
- Poisson： ${\bar{X}}$ 是 λ 的 UMVUE。

### 5.4 找 UMVUE 的流程与坑

**流程**：

1. 写联合密度，因子分解找充分统计量（通常是 $\sum T$ 或 $(X\_{1},X\_{n})$ 或 $X\_{n}$）。
2. 验证完备性（幂级数恒等/求导/指数族/拉普拉斯）。
3. 求该统计量（或其函数）的无偏函数： $E\_\theta \phi(U)=\theta$，调整常数/换函数。
4. 由 Lehmann–Scheffé 下结论；顺带给方差/效率。

**坑**：

- 仅“充分”不够唯一：还需完备性。
- 仅“完备”不够：还需充分（如 $X\_1$ 对 $U(0,\theta)$ 完备但不充分， $2X\_1$ 不是 UMVUE）。
- $U(0,\theta)$ 的 $X\_{n}$ 完备，不是 $S^{2}$ 之类。
- UMVUE 不一定达到 CRLB； $U(0,\theta)$ 无正则，不能套 CRLB（其 UMVUE 方差下界另有方法）。
- 不要与“MLE”混：通常 ${\hat{\theta}}\_{\mathrm{MLE}}\ne{\hat{\theta}}\_{\mathrm{UMVUE}}$（如 `Exp(rate)`：MLE $n/\sum X$，UMVUE $(n-1)/\sum X$）。
- 无偏估计的变换不保持无偏（ $g(\theta)$ 要用 Delta 或另行构造）。

---

## 6. 自测题（答案要点）

1. 用因子分解定理证明 $Poisson(\lambda)$ 的 $\Sigma X\_i$ 充分；并说明其完备性。
2. 设 $X\_1,\ldots,X\_n \sim \quad U(0,\theta)$，求 $\theta$ 的 UMVUE 及方差；验证 $X\_{n}$ 完备。
3. 设 $X\_i\sim Exp(rate \lambda)$，求 $\lambda$ 的 MLE、UMVUE；比较。
4. 用 Rao–Blackwell 把 $2X\_1$ 改进为 $U(0,\theta)$ 的 UMVUE（计算 $E\lbrack 2X\_1|X\_{n}\rbrack$）。
5. 判断 $T=X\_1-X\_2$（ $X\_i\sim N(\theta,1)$ 独立）是否完备统计量？说明。
6. 正态 $N(\mu,\sigma^{2})$ 双参数：写充分统计量、UMVUE of $\sigma^{2}$；为什么 MLE 不是无偏。
7. 证明：若 `U` 完备，则 `U` 的无偏函数（若存在）唯一。

**答案要点**：

1. $L=\prod e^{-\lambda}\lambda^{x\_i}/x\_i! = e^{-n\lambda}\lambda^{\Sigma x\_i}/\prod x\_i!$，只通过 $\Sigma x\_i$ 依赖 θ；令 `h(U)` 满足 $E h(U)=0 \forall\lambda$，得幂级数恒等（乘 $e^{n\lambda}$）⇒ 系数全零 ⇒ h(u)=0；完备。
2. 见 §5.1： $(n+1)X\_{n}/n$，方差 $\theta^{2}/\lbrack n(n+2)\rbrack$。
3. MLE `n/U`，有偏（ $E n/U = n\lambda/(n-1)$）；UMVUE $(n-1)/U$（因 $E(1/U)=\lambda/(n-1)$）。
4. 给定 $X\_{n}=m$ 时，最大值出现在哪一个位置是等可能的；其余 n−1 个观测条件独立同分布 `U(0,m)`（由对称性）。故
   $E\lbrack X\_1 | X\_{n}=m\rbrack  = (1/n)\cdot m + ((n-1)/n)\cdot(m/2) = (n+1)m/(2n)$，
   从而 $E\lbrack 2X\_1 | X\_{n}\rbrack  = (n+1)X\_{n}/n$，即 $2X\_1$ 经条件化变为 $(n+1)X\_{n}/n$。
5. `T~N(0,2)` 与 θ 无关； $E\_\theta\lbrack T\rbrack =0$ 但 T≠0，故分布族不完备。
6. 充分 $({\bar{X}},\sum X\_i^{2})$ 或 $({\bar{X}},S^{2})$；无偏 $S^{2}=RSS/(n-1)$，完备充分（正态双参数指数族）⇒ UMVUE；MLE ${\hat{\sigma}}^{2}=RSS/n$， $E=(n-1)\sigma^{2}/n$，有偏。
7. 见 §4.3。
