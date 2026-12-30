# 数理统计精讲（五）：最优检验——Neyman–Pearson 引理与 UMP（Hogg 第 8 章 8.1–8.2）

> **对应教材**：Hogg, McKean, Craig \*Introduction to Mathematical Statistics\* (8e) Chapter 8 \*Optimal Tests of Hypotheses\*：§8.1 Most Powerful Tests（PDF 页 484–493）、§8.2 Uniformly Most Powerful Tests（PDF 页 494–501）。
> **为什么单独一份**：老师最后一节课点名“第八章 8.1、8.2 两节的定理证明”。这两节是整个课程唯一一块“最优检验”理论：**证明题**集中在 NP 引理、推论 8.1.1（最优检验无偏）、mlr ⇒ UMP 定理；**应用题**是“给分布找最优势/UMP 检验，定临界值，算水平与功效”。
> **记号**（与教材一致）： $\theta'$ 表示 H0 的固定值， $\theta''$ 表示 H1 的固定值； $L(\theta;x)=\prod\_{i=1}^n f(x\_i;\theta)$； $k>0$ 为常数；`C` 为拒绝域（临界域）； $C^c$ 为接受域； $\gamma\_C(\theta)=P\_\theta(X\in C)$ 为功效函数。

---

## 0. 本章地图与考点清单

| 节 | 问题 | 核心概念 | 核心结论 | 考试形态 |
|---|---|---|---|---|
| 8.1 | 简单 H0 vs 简单 H1 | 最优临界域（MP 检验）、无偏检验 | 定义 8.1.1；**定理 8.1.1（Neyman–Pearson）**；注 8.1.1（必要性）；定义 8.1.2；**推论 8.1.1**；注 8.1.2（加权错误最小） | 默写 NP 证明；求 MP 检验、临界值、功效 |
| 8.2 | 简单 H0 vs 复合 H1 | UMP 检验、单调似然比 mlr | 定义 8.2.1；**mlr ⇒ UMP 定理**（正文无编号）；例 8.2.2–8.2.5；正则指数族 | 证明 mlr 定理；求 UMP 检验；说明“不存在 UMP” |
| 8.3 | 复合 H0 vs 复合 H1 | 似然比检验（一般形式） | 只须知道位置 | 了解，不背证明 |

**全章只有三个主角**：水平 $\alpha$、功效函数 $\gamma(\theta)$、拒绝域 `C`。所有题都是在这三者之间转：

$$\begin{gathered}
\text{定} H_{0}\text{、}H_{1} \quad \to \quad \text{列似然比} L(\theta')/L(\theta'') \quad \to \quad \text{化简成统计量} u(X) \text{的单调形式} \\
\to \quad \text{用} H_{0} \text{的分布定临界值} c\text{（使水平} = \alpha\text{）} \quad \to \quad \text{算功效} \gamma(\theta)=P_\theta(u(X)\in\text{拒绝域})
\end{gathered}$$


**与前后章节的关系**：

- 向前：4.5 节给了“拒绝域 / 两类错误 / 水平 / 功效”的定义，8.1 把它们升级成“在水平 α 的检验里找功效最大的”；
- 向后：8.3 的似然比检验（general LR test）处理双边/多参数等没有 UMP 的场合；
- 第 7 章（充分性）在这里直接有用：**似然比只通过充分统计量依赖样本**（§3.5），所以找最优检验只需看充分统计量。

---

## 1. 预备：检验的语言（4.5 复习 + 8.1 记号）

设样本 $X=(X\_1,\ldots,X\_n)$ 来自密度或概率质量函数 $f(x;\theta)$， $\theta\in\Omega$。把参数空间分成两块： $\theta\in\omega\_0$ 或 $\theta\in\omega\_1$， $\omega\_0\cap\omega\_1=\varnothing$， $\omega\_0\cup\omega\_1=\Omega$。假设为

$$H_0 : \theta \in \omega_0 \quad \text{（原假设）} \quad vs \quad H_1 : \theta \in \omega_1 \quad \text{（备择假设）}$$


- **检验 = 拒绝域 `C`**：样本 $x\in C$ 就拒绝 H0（接受 H1）； $x\in C^c$ 就不拒绝 H0。检验和临界域一一对应。
- **两类错误**：

| 真实情况 \ 决定 | 拒绝 H0 | 不拒绝 H0 |
|---|---|---|
| H0 真 | 第 I 类错误（弃真），概率 $P\_{\theta\in\omega\_0}(X\in C)$ | 正确 |
| H1 真 | 正确（功效） | 第 II 类错误（取伪），概率 $\beta(\theta)=1-\gamma\_C(\theta)$ |

- **水平（size / significance level）**：

$$\alpha = \max_{\theta\in\omega_0} P_\theta(X\in C) \quad \text{（}\omega_0 \text{是复合时取最大）}$$


  当 H0 简单（ $\omega\_0=\lbrace \theta'\rbrace$）时 $\alpha = P\_{\theta'}(X\in C)$；当 H0 复合时，**水平是原假设下犯第一类错误概率的最大值**（8.2 节的核心麻烦就在这儿，见 §3.7 第 (iii) 步）。
- **功效函数**： $\gamma\_C(\theta)=P\_\theta(X\in C)$。对 H1 中的 θ， $\gamma\_C(\theta)$ 就是正确拒绝 H0 的概率， $\beta(\theta)=1-\gamma\_C(\theta)$。
- **“不拒绝 H0” ≠ “接受 H0”**：只能说数据没有提供足够证据拒绝；写结论时必须用“不拒绝”。
- 两个简单假设的功效： $\gamma\_C(\theta')=\alpha$， $\gamma\_C(\theta'')=P\_{\theta''}(X\in C)$。8.1 节全部内容就是：在水平 $\alpha$ 的约束下把 $\gamma\_C(\theta'')$ 抬到最高。

---

## 2. 8.1 简单对简单：最优临界域与 Neyman–Pearson 定理

### 2.1 定义 8.1.1（最优临界域 / 最优势检验）

样本空间子集 `C` 称为检验 $H\_0: \theta=\theta'$ 对 $H\_1: \theta=\theta''$ 的**水平 α 的最优临界域（best critical region / most powerful）**，若

$$\begin{gathered}
(a) P_{\theta'}(X\in C) = \alpha \text{；} \\
(b) \text{对样本空间的任意子集} A\text{，只要} P_{\theta'}(X\in A) = \alpha\text{，就有} P_{\theta''}(X\in C) \ge P_{\theta''}(X\in A) \text{。}
\end{gathered}$$


- 读法：“在所有水平恰好为 α 的检验里，H1 真时拒绝 H0 的概率最大。”
- 定义里要求 $=\alpha$，不是 $\le\alpha$：水平 ≤α 的检验可以随机化补足到 α（见 §3.7 后的“离散情形”说明；教材习题 8.2.12 的随机化检验）。
- `C` 唯一吗？连续型下“最优”意义下唯一（只差零测集）；离散型在 $L(\theta')=kL(\theta'')$ 的边界点上可不同（注 8.1.1）。

### 2.2 定理 8.1.1（Neyman–Pearson 定理）

> 设 $X\_1,\ldots,X\_n$ 是来自密度（或 pmf） $f(x;\theta)$ 的样本， $\Omega=\lbrace \theta',\theta''\rbrace$（两个不同的固定值），`k` 是正数。若样本空间子集 `C` 满足
>
> ```
> (a) L(θ′;x)/L(θ″;x) ≤ k   对所有 x∈C ；
> (b) L(θ′;x)/L(θ″;x) ≥ k   对所有 x∈ $C^c$ ；
> (c) α = $P\_{H\_{0}}$(X∈C) 。
> ```
>
> 则 `C` 是检验简单假设 $H\_0: \theta=\theta'$ 对简单备择 $H\_1: \theta=\theta''$ 的水平 α 的最优临界域。

**怎么记 (a)(b)**：在 H0 相对 H1 下**似然小**的地方拒绝（ $L(\theta')/L(\theta'') \le k$）。换句话说，数据更支持 H1 就拒绝 H0。边界 $=k$ 的点放在哪一侧都可以（两种情形的 $\le$、 $\ge$ 都成立）。

### 2.3 定理 8.1.1 的证明（必背，默写版）

**一句话思路**：要证 $\int\_C L(\theta'') \ge \int\_A L(\theta'')$。把 `C`、`A` 各劈成“公共部分”和“独有部分”，公共部分消掉；在 `C` 比 `A` 多出的部分用 (a) 得 $L(\theta'') \ge L(\theta')/k$，在 `A` 比 `C` 多出的部分用 (b) 得 $L(\theta'') \le L(\theta')/k$；相减差出 $(1/k)(\int\_C L(\theta') - \int\_A L(\theta')) = (1/k)(\alpha-\alpha) = 0$。

**连续型的完整写法**（考试按这个写）：

$$\text{记} \int_R L(\theta) := \int_R L(\theta;x_1,\ldots,x_n) dx_1\ldots dx_n \text{。设} A \text{是任一满足} P_{\theta'}(X\in A)=\alpha \text{的集合。}$$

$$\begin{gathered}
(1) \text{拆分。}C = (C\cap A) \cup (C\cap A^c)\text{，}A = (A\cap C) \cup (A\cap C^c)\text{，且} C\cap A = A\cap C\text{，} \\
\text{所以公共部分抵消：} \\
\int_C L(\theta'') - \int_A L(\theta'') \\
= \int_{C\cap A^c} L(\theta'') - \int_{A\cap C^c} L(\theta'') \text{。} \quad (\ast )
\end{gathered}$$

$$\begin{gathered}
(2) \text{逐块用} NP \text{条件：} \\
x\in C\cap A^c \Rightarrow x\in C \quad \Rightarrow \text{由} (a) L(\theta';x) \le k L(\theta'';x)\text{，即} L(\theta'';x) \ge (1/k)L(\theta';x)\text{；} \\
x\in A\cap C^c \Rightarrow x\in C^c \quad \Rightarrow \text{由} (b) L(\theta';x) \ge k L(\theta'';x)\text{，即} L(\theta'';x) \le (1/k)L(\theta';x)\text{。} \\
\text{在对应区域上积分（被积函数逐点不等，积分后不等号保持）：} \\
\int_{C\cap A^c} L(\theta'') \ge (1/k) \int_{C\cap A^c} L(\theta') \text{；} \\
\int_{A\cap C^c} L(\theta'') \le (1/k) \int_{A\cap C^c} L(\theta') \text{。}
\end{gathered}$$

$$\begin{gathered}
(3) \text{代回} (\ast )\text{：} \\
\int_C L(\theta'') - \int_A L(\theta'') \\
\ge (1/k)\lbrack  \int_{C\cap A^c} L(\theta') - \int_{A\cap C^c} L(\theta') \rbrack  \\
= (1/k)\lbrack  \int_C L(\theta') - \int_A L(\theta') \rbrack  \quad \text{（公共部分} C\cap A \text{抵消）} \\
= (1/k)(\alpha - \alpha) = 0 \text{。}
\end{gathered}$$

$$\text{最后一步用了} (c) \text{与} A \text{的取法：}\int_C L(\theta')=P_{\theta'}(X\in C)=\alpha=P_{\theta'}(X\in A)=\int_A L(\theta')\text{。}$$

$$\begin{gathered}
(4) \text{于是} \int_C L(\theta'') \ge \int_A L(\theta'')\text{，即} P_{\theta''}(X\in C) \ge P_{\theta''}(X\in A)\text{。} \\
\text{由} A \text{的任意性，}C \text{是最优临界域。} \quad \blacksquare
\end{gathered}$$


**离散型**：把每个积分号 $\int\_R$ 换成求和 $\Sigma\_{x\in R}$，逐点比较一字不改（教材原话："the proof is the same with integration replaced by summation"）。

**自检 / 防扣分要点**：

1. 必须写出 $\int\_C L(\theta') = \alpha = \int\_A L(\theta')$ 这一步——这是全证明**唯一**用到“两个检验水平相同”的地方。漏了它证明不成立。
2. 符号方向自查：在 `C` 内比值 $L(\theta')/L(\theta'')$ 小，说明 H1 相对更被支持，拒绝 H0 才对；如果把 k 写成倒数（ $L(\theta'')/L(\theta') \le k$），全部不等号反向。
3. 提到“若不存在其他水平 α 的区域，则定理显然成立”（Hogg 原文开头）。
4. 边界点 $L(\theta')=kL(\theta'')$ 上的点放进 C 或 $C^c$ 都不破坏证明：因为放 C 时用 (a) 的 $\le$，放 $C^c$ 时用 (b) 的 $\ge$，两边都不取反。

### 2.4 注 8.1.1：必要性（了解即可）

教材的 Remark 8.1.1：条件 (a)(b)(c) 也是**必要**的。若 `A` 也是水平 α 的最优临界域，则 (8.1.5) 式 $\int\_{C\cap A^c}L(\theta'') - \int\_{A\cap C^c}L(\theta'') = 0$，而由 (2)(3) 的不等式链要想取等，`A` 必须和 `C` 同形：

- 连续型：`A` 与 `C` 只差一个零测集；
- 离散型：若 $P\_{H\_{0}}(L(\theta')=kL(\theta'')) > 0$，`A` 与 `C` 可在这些边界点上不同，但两者都满足 (a)(b)(c)。

**答简答题的说法**：必要性教科书只作“讨论”不作定理证明；记住结论“连续型最优临界域在几乎处处意义下唯一，离散型边界点可任选”即可。

### 2.5 定义 8.1.2 与推论 8.1.1：最优检验是无偏的

**定义 8.1.2（无偏检验 unbiased test）**：水平 α 的检验 `C` 称为无偏，若对一切 $\theta\in\omega\_1$，

$$P_\theta(X\in C) \ge \alpha \quad \text{（功效从不低于水平）}$$


直观：如果某个检验在 H1 下拒绝 H0 的概率还不如随机瞎拒（α），那不如抛硬币。

**推论 8.1.1**：定理 8.1.1 中水平 α 的最优临界域 `C`，其功效满足 $\gamma\_C(\theta'') = P\_{\theta''}(X\in C) \ge \alpha$。

**证明（必会，三行）**：

$$\begin{gathered}
\text{考虑一个}"\text{不看数据、只抛硬币}"\text{的检验：抛一枚正面概率为} \alpha \text{的硬币，正面则拒绝} H_{0}\text{，反面则不拒绝。} \\
\cdot \text{对} \theta=\theta'\text{（}H_{0} \text{真）：拒绝概率} = \alpha\text{，所以它的水平是} \alpha\text{；} \\
\cdot \text{对} \theta=\theta''\text{（}H_{1} \text{真）：拒绝概率} = \alpha\text{，所以它的功效是} \alpha\text{。} \\
C \text{是水平} \alpha \text{的最优临界域，按定义} 8.1.1\text{，它的功效不小于任何水平} \alpha \text{检验的功效，} \\
\text{特别地不小于这个抛硬币检验：}\gamma_C(\theta'') \ge \alpha\text{。} \quad \blacksquare
\end{gathered}$$


（教材把这个检验叫 “unreasonable test”，因为它完全无视数据。它是合法的：随机化检验允许以外部随机性决定拒绝。）

### 2.6 注 8.1.2：NP 临界域 = 最小化加权两类错误（证明小题）

设 $\alpha=\int\_C L(\theta';x)dx$， $\beta=\int\_{C^c} L(\theta'';x)dx$，给定 $d\_1,d\_2>0$，考虑线性函数

$$\begin{gathered}
d_1 \alpha + d_2 \beta = d_1 \int_C L(\theta') + d_2 \int_{C^c} L(\theta'') \\
= d_1 \int_C L(\theta') + d_2 \lbrack 1 - \int_C L(\theta'')\rbrack  \\
= d_2 + \int_C \lbrack  d_1 L(\theta') - d_2 L(\theta'') \rbrack  \text{。}
\end{gathered}$$


要让这个量最小，就把使被积函数为负的点全部收进 `C`：

$$d_1 L(\theta') - d_2 L(\theta'') < 0 \quad \Leftrightarrow \quad L(\theta')/L(\theta'') < d_2/d_1 = k \text{。}$$


这正是 NP 定理 (a)(b) 的临界域（取 $k=d\_2/d\_1$； $=k$ 的边界点对积分无影响）。**结论**：NP 引理也可表述成“使 $d\_1\alpha+d\_2\beta$ 最小的检验”。

特例 $d\_1=d\_2$：最小化 $\alpha+\beta = 1 + \alpha - \text{功效}$，即最大化 $\text{功效} - \alpha$。

### 2.7 用 NP 定理求 MP 检验：四步操作

```
① 写似然比  Λ(x) = L(θ′;x) / L(θ″;x) = ∏ f(x_i;θ′)/f(x_i;θ″) ；
② 化简：取对数、约掉与 x 无关的因子，化成 u(x) ≤ c 或 u(x) ≥ c（注意单调方向）；
③ 定 c：在 H0（θ=θ′）下求 u(X) 的分布，由 P_{θ′}(u(X)∈拒绝域) = α 解出 c；
④ 算功效：γ(θ″) = P_{θ″}(u(X)∈拒绝域)（用 H1 下的分布；n 大时可用 CLT 近似）。
```

**化简口诀**：指数族 $f(x;\theta)=\exp\lbrack p(\theta)K(x)+H(x)+q(\theta)\rbrack$ 的似然比只留下 $\lbrack p(\theta')-p(\theta'')\rbrack \Sigma K(x\_i) + n\lbrack q(\theta')-q(\theta'')\rbrack$，所以统计量必是 $\Sigma K(X\_i)$，方向由 $p(\theta')-p(\theta'')$ 的符号决定。

### 2.8 例题

#### 例 8.1.1（二项分布，n=5：离散情形怎么选点）

$X\sim Bin(5,\theta)$， $H\_0: \theta=1/2$ vs $H\_1: \theta=3/4$。把 `f(x;1/2)`、`f(x;3/4)` 与比值列成表（分母统一成 1024）：

| x | 0 | 1 | 2 | 3 | 4 | 5 |
|---|---|---|---|---|---|---|
| `f(x;1/2)` | 32/1024 | 160/1024 | 320/1024 | 320/1024 | 160/1024 | 32/1024 |
| `f(x;3/4)` | 1/1024 | 15/1024 | 90/1024 | 270/1024 | 405/1024 | 243/1024 |
| `f(x;1/2)/f(x;3/4)` | 32 | 32/3 | 32/9 | 32/27 | 32/81 | 32/243 |

- **α=1/32**：水平 1/32 的集合只有 `{0}` 或 `{5}`。比值在 $x=5$ 最小（`32/243`），选 $C=\lbrace 5\rbrace$：功效 `243/1024`，远大于 `{0}` 的 `1/1024`。⇒ 最优临界域 $C=\lbrace 5\rbrace$。
- **α=6/32**：水平 6/32 的候选是 `{0,1}`、`{0,4}`、`{1,5}`、`{4,5}`；比值最小的两个点是 x=4,5 ⇒ $C=\lbrace 4,5\rbrace$，功效 $(405+243)/1024 = 648/1024 \approx 0.633$。
- **一般规则**：把比值 $f(x;\theta')/f(x;\theta'')$ **从小到大**排，依次把点收进 C 直到 H0 下的概率加起来等于 α（达不到就用随机化补，见 §5 易错 3）。这就是离散版“用 NP 引理”。

#### 例 8.1.2（正态均值，单侧，n=25）

$X\_1,\ldots,X\_n \sim \quad N(\theta,1)$， $H\_0: \theta=\theta'=0$ vs $H\_1: \theta=\theta''=1$。

$$\begin{gathered}
\Lambda(x) = L(0;x)/L(1;x) \\
= \exp\lbrack  -\tfrac{1}{2}\Sigma x_i^{2} + \tfrac{1}{2}\Sigma(x_i-1)^{2} \rbrack  \\
= \exp\lbrack  -\Sigma x_i + n/2 \rbrack  \quad \le k \\
\Leftrightarrow \quad -\Sigma x_i + n/2 \le \log k \quad \Leftrightarrow \quad \Sigma x_i \ge n/2 - \log k = c \quad \Leftrightarrow \quad {\bar{X}} \ge c/n = c_1 \text{。}
\end{gathered}$$


$H\_0$ 下 ${\bar{X}} \sim \quad N(0, 1/n)$，所以 $c\_1 = z\_{1-\alpha}/\sqrt{n}$。

- $n=25, \alpha=0.05$： $c\_1 = qnorm(0.95, 0, 1/5) = 0.329$，拒绝域 ${\bar{X}} \ge 0.329$。
- 功效： $\gamma(1) = P\_{\theta=1}({\bar{X}} \ge 0.329) = 1 - \Phi((0.329-1)/0.2) = \Phi(3.355) = 0.9996$。
- 注意方向：H1 在右侧（θ″>θ′），拒绝域也是右侧 ${\bar{X}} \ge c\_1$；若 $H\_1: \theta=-1$（习题 8.1.1），比值变成 $\exp\lbrack \Sigma x\_i + n/2\rbrack  \le k$ ⇔ ${\bar{X}} \le -0.329$，功效同为 0.9996（对称）。

#### 例 8.1.3（泊松 vs 几何：两个分布，非参数，离散）

$H\_0: f(x)=e^{-1}/x!$（Poisson(1)） vs $H\_1: f(x)=(1/2)^{x+1}$（几何 p=1/2）， $x=0,1,2,\ldots$。 $n=1, k=1$。

```
g(x)/h(x) = [e^{−1}/x!] / [(1/2)^{x+1}] = 2 e^{−1} 2^x / x! ≤ 1
⇔ 2^x/x! ≤ e/2 ≈ 1.359 。
x=0: 1 ≤ 1.359 ✓； x=1: 2 ✗； x=2: 2 ✗； x=3: 8/6=1.333 ✓； x≥3 递减 ⇒ 全 ✓。
⇒ C = {0, 3, 4, 5, …} 。
```

- 水平：`α = P_{H0}(X∈C) = 1 − P(X=1) − P(X=2) = 1 − e^{−1} − e^{−1}/2 = 1 − 1.5e^{−1} ≈ 0.4482`。
- 功效： $\gamma = P\_{H\_{1}}(X\in C) = 1 - (1/2)^{2} - (1/2)^{3} = 1 - 1/4 - 1/8 = 0.625$。
- 意义：H0、H1 不必是同一族参数的假设，甚至不必独立同分布参数化（教材指出 NP 定理证明从未用到“一个参数”或“独立性”）。

### 2.9 教材 8.1 习题精选（速解表，考前手推一遍）

| 题 | 设定 | 拒绝域（化简结果） | 关键步骤 / 数值 |
|---|---|---|---|
| 8.1.1 | $N(\theta,1)$，H0: θ=0 vs H1: θ=−1，n=25, α=0.05 | ${\bar{X}} \le -0.329$ | $\Lambda=\exp\lbrack \Sigma x\_i+n/2\rbrack \le k$；功效 $\Phi(3.355)=0.9996$ |
| 8.1.2 | $Exp(mean \theta)$，H0: θ=2 vs H1: θ=4，n=2 | $X\_1+X\_2 \ge c$ | $\Lambda=4 e^{-\Sigma x/4}\le k$ |
| 8.1.3 | 同上，H1: θ=6 及任意 θ″>2 | $X\_1+X\_2 \ge c$ | $\Lambda=(\theta''/2)^{2} \exp\lbrack -(1/2-1/\theta'')\Sigma x\rbrack$， $1/2-1/\theta''>0$ |
| 8.1.4 | $N(0,\sigma^{2})$，n=20，H0: σ²=1 vs H1: σ²=3，α=0.10 | $\Sigma X\_i^{2} \ge 28.412$ | $c=\chi^{2}\_{20,0.90}$；也是 σ²=6 与任意 σ²>1 的最优（UMP） |
| 8.1.5 | $f(x;\theta)=\theta(1-x)^{\theta-1}$，H0: θ=2 vs H1: θ=1 | $\prod(1-X\_i) \le c$ | $\Lambda=2^n \prod(1-x\_i) \le k$ |
| 8.1.6 | $N(\theta\_1,\theta\_2)$，n=25，H0: (0,1) vs H1: (1,2) | $\Sigma x\_i^{2} + 2\Sigma x\_i \ge c$ | 比值 $=2^{n/2}\exp\lbrack -\tfrac{1}{4}\Sigma x^{2}-\tfrac{1}{2}\Sigma x+n/4\rbrack$ |
| 8.1.7 | $N(\theta,64)$，H0: θ=50 vs H1: θ=55 | ${\bar{X}} \ge c$ | α=0.05, 功效 0.80 ⇒ $n\approx16, c\approx53.29$ |
| 8.1.8 | $Beta(1/2,\theta)$，H0: θ=2 vs H1: θ=3 | $\prod(1-X\_i) \ge c$ | 密度 $∝x^{-1/2}(1-x)^{\theta-1}$，比值 $∝\prod(1-x\_i)^{-1}$ |
| 8.1.9 | Bernoulli，H0: p=1/3 vs H1: p=1/4 | $\Sigma X\_i \le c$ | CLT： $n\approx255, c\approx72$（ $n/12 \approx 1.330\sqrt{n}$） |
| 8.1.10 | Poisson(θ)，n=10，H0: θ=0.1 vs H1: θ=0.5，C={Σ $x\_i$≥3} | $\Sigma X\_i \ge 3$ | $\alpha=1-e^{-1}(1+1+1/2)\approx0.0803$；功效 $1-e^{-5}(1+5+12.5)\approx0.8753$ |

> 8.1.7 的两方程： $c = 50 + 1.6449\times8/\sqrt{n}$（H0）与 $c = 55 - 0.8416\times8/\sqrt{n}$（H1），相减得 $5 = 2.4865\times8/\sqrt{n}$ ⇒ $\sqrt{n}\approx3.978$， $n\approx15.8 \to 16$， $c\approx53.29$。

### 2.10 8.1 题型模板

- **求 MP 检验**：四步操作（§2.7）→ 最后写“由 NP 定理，这是水平 α 的最优临界域”。
- **证明最优性**：要么直接验证 NP 三条件 (a)(b)(c)，要么算两个检验的功效比较；如果题目给了 $u(X)\le c$ 的形式，就反推 `k`（`k` 与 `c` 一一对应）。
- **证明无偏性**：搬推论 8.1.1 的“抛硬币”论证（§2.5）。
- **加权错误最优化**：注 8.1.2 的恒等变形（§2.6）。

---

## 3. 8.2 简单对复合：UMP 检验与单调似然比

### 3.1 定义 8.2.1（一致最大功效 UMP 临界域）

`C` 称为检验 $H\_0: \theta=\theta\_0$（简单）对复合备择 $H\_1$（如 $\theta>\theta\_0$）的**水平 α 的一致最大功效（uniformly most powerful, UMP）临界域**，若：`C` 对 $H\_1$ 中**每一个**简单假设 $\theta=\theta'\in\omega\_1$，都是水平 α 的最优临界域。

- 直观：“同一块拒绝域，对 H1 里所有可能的 θ 同时最优”。
- 注意：“uniformly”说的是**对 θ**一致，不是对 α；但若拒绝域形如 $u(x)\ge c$，改 c 就能得到所有可达 α 的 UMP 检验（教材最后的 Remark）。
- **UMP 不一定存在**（例 8.2.3）。存在时，NP 引理就是找它的工具。

### 3.2 例 8.2.2： $N(0,\theta)$ 的方差单侧检验（UMP 存在）

$X\_1,\ldots,X\_n \sim \quad N(0,\theta)$， $\theta>0$ 未知， $H\_0: \theta=\theta\_0$ vs $H\_1: \theta>\theta\_0$。联合密度

$$L(\theta;x) = (2\pi\theta)^{-n/2} \exp\lbrack  -(1/(2\theta)) \Sigma x_i^{2} \rbrack  \text{。}$$


对任意 $\theta''>\theta\_0$：

$$L(\theta_0;x)/L(\theta'';x) = (\theta''/\theta_0)^{n/2} \exp\lbrack  -((\theta''-\theta_0)/(2\theta_0\theta'')) \Sigma x_i^{2} \rbrack  \le k$$


因为 $\theta''-\theta\_0>0$，指数上的系数为正，所以等价于

$$\Sigma x_i^{2} \ge (2\theta_0\theta''/(\theta''-\theta_0)) \lbrack  (n/2)\log(\theta''/\theta_0) - \log k \rbrack  = c \text{。}$$


- $H\_0$ 下 $\Sigma X\_i^{2}/\theta\_0 \sim \quad \chi^{2}(n)$，由 $P\_{\theta\_0}(\Sigma X\_i^{2}/\theta\_0 \ge c/\theta\_0) = \alpha$ 得 $c/\theta\_0 = \chi^{2}\_{n,1-\alpha}$，即 $c = \theta\_0 \chi^{2}\_{n,1-\alpha}$。
- **关键**：拒绝域 $\lbrace \Sigma x\_i^{2} \ge c\rbrace$ 与 $\theta''$ 无关（c 只由 $\theta\_0$、α、n 决定），所以它对每个 $\theta''>\theta\_0$ 都是水平 α 的最优势检验 ⇒ 是 UMP。
- 数值： $n=15, \alpha=0.05, \theta\_0=3$ ⇒ $c/3 = \chi^{2}\_{15,0.95} = 24.996$， $c = 74.988$。

### 3.3 例 8.2.3： $N(\theta,1)$ 的均值双侧检验（不存在 UMP）

$X\_1,\ldots,X\_n \sim \quad N(\theta,1)$， $H\_0: \theta=\theta\_0$ vs $H\_1: \theta\ne\theta\_0$。对任意 $\theta'\ne\theta\_0$：

$$L(\theta_0;x)/L(\theta';x) = \exp\lbrack  -(\theta'-\theta_0)\Sigma x_i + (n/2)(\theta'^{2}-\theta_0^{2}) \rbrack  \le k \text{。}$$


- 若 $\theta'>\theta\_0$：等价于 $\Sigma x\_i \ge (n/2)(\theta'+\theta\_0) - \log k/(\theta'-\theta\_0)$，拒绝域**上侧**（ ${\bar{X}} \ge c\_1$）；
- 若 $\theta'<\theta\_0$：除以负数不等号反向，等价于 $\Sigma x\_i \le (n/2)(\theta'+\theta\_0) - \log k/(\theta'-\theta\_0)$，拒绝域**下侧**（ ${\bar{X}} \le c\_2$）。

两侧方向相反，同一块拒绝域不可能同时对 $\theta'>\theta\_0$ 和 $\theta'<\theta\_0$ 最优 ⇒ **不存在 UMP 检验**。

- 补一句（教材原话）：若备择限制为单侧 $H\_1: \theta>\theta\_0$ 或 $H\_1: \theta<\theta\_0$，则各有 UMP（分别取 ${\bar{X}}\ge c\_1$ 或 ${\bar{X}}\le c\_2$，这正是 §3.7 mlr 的结论）。
- 双侧怎么办？用 8.3 的似然比检验（对称取 $|{\bar{X}}-\theta\_0|\ge c$）或 UMP 无偏检验（UMPU）。

### 3.4 例 8.2.4：泊松均值的单侧检验（UMP）

$X\_1,\ldots,X\_n \sim \quad Poisson(\theta)$， $H\_0: \theta=0.1$ vs $H\_1: \theta>0.1$。对 $\theta''>0.1$：

$$L(0.1;x)/L(\theta'';x) = \prod (0.1/\theta'')^{x_i} \cdot e^{-10(0.1-\theta'')} = (0.1/\theta'')^{\Sigma x_i} e^{-10(0.1-\theta'')} \le k$$


因为 $0.1/\theta''<1$，取对数后 $\Sigma x\_i \ge \lbrack \log k + 10(1-\theta'')\rbrack  / \log(0.1/\theta'')$（除以负数变号）。拒绝域 $\Sigma x\_i\ge c$，与 $\theta''$ 无关 ⇒ UMP。特别地 $\Sigma x\_i\ge3$ 对 $\theta=0.1$ vs $\theta=0.5$ 是最优的（习题 8.1.10），所以也对所有 $\theta>0.1$ 最优。

### 3.5 为什么只看充分统计量（教材的“important observation”）

若 $Y=u(X\_1,\ldots,X\_n)$ 是 θ 的充分统计量，由因子分解

$$L(\theta;x) = k_1(u(x);\theta)\cdot k_2(x) \text{，} \quad k_2 \text{与} \theta \text{无关，}$$


于是任意两点的似然比为

$$L(\theta';x)/L(\theta'';x) = k_1(u(x);\theta')/k_1(u(x);\theta'') \text{，}$$


**只通过 `u(x)` 依赖样本**。所以 NP 引理给出的最优检验（以及 UMP）一定是充分统计量的函数：找最优检验时无需考虑其他统计量。这也把第 7 章和第 8 章连起来了。

### 3.6 定义 8.2.2：单调似然比（mlr）

称似然 $L(\theta;x)$ 关于统计量 $y=u(x)$ 有**单调似然比（monotone likelihood ratio, mlr）**，若对任意 $\theta\_1<\theta\_2$，比值

$$L(\theta_1;x)/L(\theta_2;x) = g(y) \quad \text{（是} y=u(x) \text{的单调函数）}$$


- **单调递减**型（g 递减）： $\theta\_1<\theta\_2$ 时，`y` 越大越支持 $\theta\_2$（大参数）。此时备择在右侧的检验拒绝域取 `y 大`。
- **单调递增**型（g 递增）： $\theta\_1<\theta\_2$ 时，`y` 越大越支持 $\theta\_1$。把下面定理的不等号全部反向即可。
- “单调”不必严格单调；只要单调不减/不增，广义反函数/分位数处理即可（Hogg 用“monotone”）。

### 3.7 定理（8.2 正文核心结论，无编号）：mlr ⇒ UMP

> **定理（mlr 定理）**：设 $L(\theta;x)$ 关于 $y=u(x)$ 有**单调递减**似然比，考虑
>
> ```
> $H\_0$ : θ ≤ $\theta\_0$    vs    $H\_1$ : θ > $\theta\_0$         （单侧）
> ```
>
> 则水平 α 的 UMP 检验为： $Y=u(X) \ge c\_Y$ 时拒绝 $H\_0$，其中 $c\_Y$ 由 $\alpha = P\_{\theta\_0}(Y \ge c\_Y)$ 决定。检验的功效函数 $\gamma\_Y(\theta)$ 在 θ 上单调不减，检验无偏。

**证明（必背，三步）**：

$$\text{设} \theta_1 < \theta_2 \text{时} L(\theta_1;x)/L(\theta_2;x) = g(Y)\text{，}g \text{单调递减。}$$

$$\begin{gathered}
\text{第} (i) \text{步} \quad \text{固定} \theta'' > \theta_0\text{。由} NP \text{定理，检验} H_0: \theta=\theta_0 \text{对} H_1: \theta=\theta'' \text{的最优水平} \alpha \text{临界域是} \\
C = \{ x : L(\theta_0;x)/L(\theta'';x) \le k \} \text{，} \\
\text{其中} k \text{由} \alpha = P_{\theta_0}(X\in C) \text{确定。由} \theta_0 < \theta'' \text{及} mlr\text{，} \\
L(\theta_0;x)/L(\theta'';x) = g(u(x)) \text{单调递减，} \\
\text{所以} g(Y) \le k \Leftrightarrow Y \ge g^{-1}(k) ≡ c \text{，} \\
\text{且} \alpha = P_{\theta_0}(Y \ge c)\text{。}c \text{只依赖} \theta_0 \text{与} \alpha\text{，不依赖} \theta''\text{。}
\end{gathered}$$

$$\begin{gathered}
\text{第} (ii) \text{步} \quad \text{因此拒绝域} \{Y \ge c\} \text{对每一个} \theta'' > \theta_0 \text{都是水平} \alpha \text{的最优临界域} \\
\text{（对简单原假设} \theta=\theta_0\text{）。}——"\text{一致最优}"\text{的对象已经齐了。}
\end{gathered}$$

$$\begin{gathered}
\text{第} (iii) \text{步} \text{现在把原假设升级为复合的} H_0: \theta\le\theta_0\text{。要证它的水平恰好是} \alpha\text{：} \\
\alpha_{H0} = \max_{\theta\le\theta_0} \gamma_Y(\theta) = \gamma_Y(\theta_0) = \alpha \text{。} \\
\text{为此证} \gamma_Y(\theta) \text{单调不减。任取} \theta_1 < \theta_2\text{（都在} \Omega \text{内）：} \\
\cdot \text{把第} (i) \text{步的} \theta_0 \text{换成} \theta_1\text{，同样的论证表明} \{Y \ge c_{\theta_1}\}\text{（}c_{\theta_1} \text{由} \\
P_{\theta_1}(Y \ge c_{\theta_1}) = \gamma_Y(\theta_1) \text{决定）是检验} \theta=\theta_1 \text{对} \theta=\theta_2 \text{的最优临界域；} \\
\cdot \text{但满足} P_{\theta_1}(Y \ge c) = \gamma_Y(\theta_1) \text{的} c \text{就是上面那个} c\text{，所以拒绝域仍是} \{Y \ge c\}\text{，} \\
\text{即} \{Y \ge c\} \text{是检验} \theta_1 \text{对} \theta_2 \text{的最优势检验，其}"\text{水平}"\text{为} \gamma_Y(\theta_1)\text{；} \\
\cdot \text{由推论} 8.1.1\text{（最优检验的功效不低于其水平），该检验在} \theta_2 \text{的功效}
\end{gathered}$$

$$\begin{gathered}
\gamma_Y(\theta_2) \ge \gamma_Y(\theta_1) \text{。} \\
\text{所以} \theta \mapsto \gamma_Y(\theta) \text{单调不减，从而} \max_{\theta\le\theta_0} \gamma_Y(\theta) = \gamma_Y(\theta_0) = \alpha \text{，} \\
\text{且对} \theta>\theta_0 \text{有} \gamma_Y(\theta) \ge \alpha\text{（无偏）。结合第} (ii) \text{步即得} UMP\text{。} \quad \blacksquare
\end{gathered}$$


**单调递增型 mlr**：若 $L(\theta\_1;x)/L(\theta\_2;x)$ 关于 `y` 递增（ $\theta\_1<\theta\_2$），把上面所有 $\le/\ge$ 反向：对 $H\_0: \theta\le\theta\_0$ vs $H\_1: \theta>\theta\_0$，拒绝域为 $Y \le c\_Y$（ $\alpha=P\_{\theta\_0}(Y\le c\_Y)$）；对 $H\_0: \theta\ge\theta\_0$ vs $H\_1: \theta<\theta\_0$，拒绝域为 $Y \ge c\_Y$。

**答“证明 mlr 定理”的得分点**：

1. 第 (i) 步明确写出“用 NP 定理 + g 递减 ⇒ 拒绝域化为 $Y\ge c$”；
2. 指出 `c` 与 $\theta''$ 无关（这是从“简单对简单”升到“对复合备择一致”的关键）；
3. 第 (iii) 步必须处理**复合原假设的水平**——用推论 8.1.1 证功效单调不减，得 $\max\_{\theta\le\theta\_0} \gamma(\theta)=\gamma(\theta\_0)=\alpha$；漏掉这步扣分最重；
4. 顺带得出无偏（对 $\theta>\theta\_0$， $\gamma(\theta)\ge\alpha$；习题 8.2.14）。

**离散情形与临界值**：若 `Y` 离散， $P\_{\theta\_0}(Y\ge c)$ 不能恰好等于 α，可把临界值取成满足 $\le\alpha$ 的最大拒绝域（检验水平 ≤α），或做随机化（在边界 $Y=c$ 上以概率 `p` 拒绝，见习题 8.2.12）。定理本身取 $c\_Y$ 为满足 $\alpha=P\_{\theta\_0}(Y\ge c\_Y)$ 的值（连续时总可取到；离散随机化时也取到）。

### 3.8 例 8.2.5：Bernoulli 的 mlr

$X\_1,\ldots,X\_n \sim \quad Bernoulli(\theta)$， $0<\theta<1$， $\theta\_1<\theta\_2$：

$$\begin{gathered}
L(\theta_1;x)/L(\theta_2;x) = \lbrack \theta_1^{\Sigma x_i}(1-\theta_1)^{n-\Sigma x_i}\rbrack  / \lbrack \theta_2^{\Sigma x_i}(1-\theta_2)^{n-\Sigma x_i}\rbrack  \\
= \lbrack \theta_1(1-\theta_2)/(\theta_2(1-\theta_1))\rbrack ^{\Sigma x_i} \cdot \lbrack (1-\theta_1)/(1-\theta_2)\rbrack ^n \text{。}
\end{gathered}$$


因 $\theta\_1<\theta\_2$ ⇒ $\theta\_1/\theta\_2<1$ 且 $(1-\theta\_2)/(1-\theta\_1)<1$ ⇒ 方括号内 $<1$，所以比值是 $Y=\Sigma X\_i$ 的**递减**函数（mlr in $\Sigma X\_i$）。

- $H\_0: \theta\le\theta\_0$ vs $H\_1: \theta>\theta\_0$：UMP 拒绝域 $\Sigma X\_i \ge c$，`c` 由 $P\_{\theta\_0}(Bin(n,\theta\_0)\ge c)=\alpha$ 定（离散取最接近/随机化）。
- $H\_0: \theta\ge\theta\_0$ vs $H\_1: \theta<\theta\_0$：UMP 拒绝域 $\Sigma X\_i \le c$， $P\_{\theta\_0}(\Sigma X\_i \le c)=\alpha$（即习题 8.2.1/8.2.12 的设定）。

### 3.9 正则指数族：mlr 的一般结论（推导要会）

设单观测密度属于**正则指数族**（支撑 S 与 θ 无关）：

$$f(x;\theta) = \exp\lbrack  p(\theta)K(x) + H(x) + q(\theta) \rbrack  \text{，} \quad x\in S \text{，}$$


且 $p(\theta)$ 是 θ 的**递增**函数。则

$$L(\theta_1;x)/L(\theta_2;x) = \exp\lbrack  (p(\theta_1)-p(\theta_2)) \Sigma K(x_i) + n(q(\theta_1)-q(\theta_2)) \rbrack  \text{。}$$


当 $\theta\_1<\theta\_2$ 时 $p(\theta\_1)-p(\theta\_2)<0$，所以比值是 $Y=\Sigma K(X\_i)$ 的**递减**函数 ⇒ 关于 $Y=\Sigma K(X\_i)$ 有 mlr。于是（**下表两行以 $p(\theta)$ 递增为前提**）：

| 假设 | UMP 水平 α 拒绝域 | 临界值确定 |
|---|---|---|
| $H\_0: \theta\le\theta\_0$ vs $H\_1: \theta>\theta\_0$ | $\Sigma K(X\_i) \ge c$ | $\alpha = P\_{\theta\_0}(\Sigma K(X\_i) \ge c)$ |
| $H\_0: \theta\ge\theta\_0$ vs $H\_1: \theta<\theta\_0$ | $\Sigma K(X\_i) \le c$ | $\alpha = P\_{\theta\_0}(\Sigma K(X\_i) \le c)$ |

**常见分布对照表（背熟 K 与 p(θ) 的符号）**：

| 分布 | 密度写法 | $p(\theta)$ | `K(x)` | 统计量 `Y` | $p(\theta)$ 方向 |
|---|---|---|---|---|---|
| $Bernoulli(\theta)$ | $\theta^x(1-\theta)^{1-x}$ | $\log(\theta/(1-\theta))$ | `x` | $\Sigma X\_i$ | 递增 |
| $Poisson(\theta)$ | $e^{-\theta}\theta^x/x!$ | $\log \theta$ | `x` | $\Sigma X\_i$ | 递增 |
| $Exp(rate \theta)$ | $\theta e^{-\theta x}$ | $-\theta$ | `x` | $\Sigma X\_i$ | 递减（见下注） |
| $N(\mu,\sigma^{2})$（σ² 已知，参数 μ） | $\exp\lbrack  (\mu/\sigma^{2})x - x^{2}/(2\sigma^{2}) - \mu^{2}/(2\sigma^{2}) - \tfrac{1}{2}\log(2\pi\sigma^{2})\rbrack$ | $\mu/\sigma^{2}$ | `x` | $\Sigma X\_i$ | 递增 |
| $N(0,\theta)$（参数 θ=方差） | $\exp\lbrack  -x^{2}/(2\theta) - \tfrac{1}{2}\log(2\pi\theta)\rbrack$ | $-1/(2\theta)$ | $x^{2}$ | $\Sigma X\_i^{2}$ | 递增 |
| $Beta(\theta,1)$ | $\theta x^{\theta-1}=\exp\lbrack \theta \log x + \log \theta\rbrack$ | $\theta$ | `log x` | $\Sigma \log X\_i$ | 递增 |
| $f(x;\theta)=\theta(1-x)^{\theta-1}, 0<x<1$ | $\exp\lbrack \theta \log(1-x) + \log \theta\rbrack$ | $\theta$ | $\log(1-x)$ | $\Sigma \log(1-X\_i)$ | 递增 |

> 注： $Exp(rate \theta)$ 的 $p(\theta)=-\theta$ 递减，代入上面的推导， $\theta\_1<\theta\_2$ 时 $p(\theta\_1)-p(\theta\_2)>0$，比值是 $\Sigma X\_i$ 的**递增**函数（即对 θ 是“递增 mlr 型”）。所以不能盲目套“递减 mlr”的结论——**方向由 $p(\theta')-p(\theta'')$ 的符号决定**，最稳妥的方法是每次直接从似然比算起（如 §2.7 四步）。同理 $Beta(\theta,1)$ 的 $K=\log x$， $\Sigma\log X\_i$ 越大越支持大 θ。

### 3.10 什么时候没有 UMP？怎么答“不存在”

**典型反例**：

- $N(\theta,1)$ 均值双侧（例 8.2.3）： $\theta'>\theta\_0$ 要上侧拒绝域， $\theta'<\theta\_0$ 要下侧，矛盾；
- $N(0,\theta)$ 方差双侧（习题 8.2.6）：同理，一侧要 $\Sigma x^{2}\ge c$，另一侧要 $\Sigma x^{2}\le c$；
- 任何“单侧方向相反”的复合备择，只要似然比方向相反，就不存在 UMP。

**标准答法**（三步）：

```
① 对 H1 里两个方向的简单备择 θ′<θ_0 与 θ″>θ_0 分别用 NP 引理求最优势拒绝域；
② 说明这两个拒绝域形状相反（一个上侧、一个下侧），不存在同时包含两者的检验；
③ 结论：不存在 UMP 检验（H1 为单侧时存在；双侧可改用似然比检验 8.3 / UMPU）。
```

### 3.11 8.2 教材习题精选

| 题 | 设定 | 要点 |
|---|---|---|
| 8.2.1 | Bernoulli，H0: θ=1/5 vs H1: θ<1/5，n=10，拒绝 $\Sigma x\_i\le2$ | 求功效函数 $\gamma(\theta)=\Sigma\_{k=0}^2 C(10,k)\theta^k(1-\theta)^{10-k}$， $0<\theta\le1/5$ |
| 8.2.2 | $f(x;\theta)=1/(\theta-1)$， $1<x<\theta$，n=4， $Y\_4$ 最大 | 次序统计量功效函数（F(y)=(y−1)/(θ−1)） |
| 8.2.3 | $N(\theta,9)$，n=16，H1: θ>0，拒绝 ${\bar{X}}\ge c$ | 功效 $\gamma(\theta)=1-\Phi((c-\theta)/(3/4))$ |
| 8.2.4 | $N(\mu\_1,144)$、 $N(\mu\_2,256)$ 各 n 个，θ= $\mu\_1$− $\mu\_2$，H1: θ>0，拒绝 ${\bar{X}}-{\bar{Y}}\ge c$ | 方差 `400/n`；α=0.05、γ(8)=0.80 ⇒ $n\approx39, c\approx5.27$ |
| 8.2.5 | $N(0,\theta)$ 的 mlr | 关于 $\Sigma X\_i^{2}$ 有递减 mlr； $H\_1: \theta<\theta\_0$ 拒绝 $\Sigma X\_i^{2}\le c$ |
| 8.2.6 | $N(0,\theta)$ 双侧 | 不存在 UMP（两侧拒绝域相反） |
| 8.2.7 | $N(\theta,64)$，n=36，H0: θ=50 vs H1: θ>50，α=0.10 | ${\bar{X}} \ge 50 + 1.2816\times8/6 \approx 51.71$ |
| 8.2.8 | $N(\theta,25)$，H0: θ=16 vs H1: θ<16，γ(16)=0.05，γ(14)=0.90 | $n\approx54$， $c\approx14.88$（ $2 = (1.6449+1.2816)\times5/\sqrt{n}$） |
| 8.2.9 | Bernoulli，H0: θ=0.1 vs H1: θ>0.1，γ(0.1)=0.05，γ(0.2)=0.80 | CLT： $n\approx69, c\approx11$（按连续近似，有限样本微调） |
| 8.2.10 | 例 8.2.1 的 Gamma(2,θ)，n=2，Z= $X\_1+X\_2$ | $Z\sim Gamma(2,\theta)$， $f\_Z=z e^{-z/\theta}/\theta^{2}$； $\gamma(\theta)=e^{-9.5/\theta}(1+9.5/\theta)$；一般 n： $\Sigma X\_i\sim Gamma(n,\theta)$，功效为单积分 $\int\_c^\infty z^{n-1}e^{-z/\theta}/(\Gamma(n)\theta^n)dz$ |
| 8.2.11 | $f(x;\theta)=\theta(1-x)^{\theta-1}$，H0: θ= $\theta\_0$ vs H1: θ< $\theta\_0$ | $\theta\_1<\theta\_2$ 时 $L(\theta\_1)/L(\theta\_2)=(\theta\_1/\theta\_2)^n \prod(1-x\_i)^{\theta\_1-\theta\_2}$ 关于 $Y=\prod(1-X\_i)$ 递减 ⇒ 递减 mlr；备择小参数 ⇒ 拒绝 $\prod(1-X\_i) \le c$（或 $\Sigma\log(1-X\_i) \le c'$） |
| 8.2.12 | Bernoulli，H0: θ=1/2 vs H1: θ<1/2，n=5，拒绝 $Y=\Sigma X\_i\le c$ | (a) mlr ⇒ UMP；(b) c=1：α=6/32；(c) c=0：α=1/32；(d) 随机化：Y=0 拒绝 + Y=1 以 1/5 概率拒绝 ⇒ α=2/32 |
| 8.2.13 | Gamma(α=2,β=θ)，H0: θ=1 vs H1: θ>1 | $Y=\Sigma X\_i\sim Gamma(2n,\theta)$；UMP 拒绝 $Y\ge c$；H0 下 $2Y\sim \chi^{2}(4n)$ ⇒ $c=\tfrac{1}{2}\chi^{2}\_{4n,0.95}$；功效 $\int\_c^\infty y^{2n-1}e^{-y/\theta}/(\Gamma(2n)\theta^{2n})dy$ |
| 8.2.14 | 证明 mlr 检验无偏 | 即 §3.7 第 (iii) 步： $\gamma\_Y$ 单调不减 ⇒ 对 $\theta>\theta\_0$ 有 $\gamma\_Y(\theta)\ge\gamma\_Y(\theta\_0)=\alpha$ |

---

## 4. 8.3 似然比检验：只需知道位置

- 8.1/8.2 的 MP/UMP 只适用于“简单 vs 简单”或“简单 vs 单侧复合”。对一般情形 $H\_0: \theta\in\omega$ vs $H\_1: \theta\in\omega^c$（θ 可以是向量），8.3 定义**似然比统计量** $\Lambda = \sup\_{\theta\in\omega} L(\theta;x) / \sup\_{\theta\in\Omega} L(\theta;x)$，拒绝 $\Lambda$ 小的区域（等价于 $-2\log\Lambda$ 大）。
- 它在正态均值/方差检验里给出 t 检验、卡方检验等经典检验；大样本下 $-2\log\Lambda$ 近似 $\chi^{2}$ 分布。
- **本课程期末重心**：老师点名的是 8.1、8.2 的定理证明；8.3 的推导（正态均值的 LR 检验等）不作要求，知道“没有 UMP 时用 LR 检验”这句话即可。与第 6 章课件的“区间原假设 LR 检验”思想相同（都是比较受约束/无约束的最大似然），但课件用的是 $T\_{LR}=2(\ell({\hat{\theta}})-\ell({\tilde{\theta}}))$ 的写法，注意对接。

---

## 5. 高频易错点与易混对照

**易错点**

1. **拒绝域方向反了**：先看 $L(\theta')/L(\theta'')$ 关于统计量是增还是减，再看不等式除以负号时是否变号；算完代一个数验一下（例如 $\theta''>\theta'$ 时，H1 该更容易拒绝，拒绝域应指向“数据更大/更极端”的一侧）。
2. **把 NP 条件写成比值 $L(\theta'')/L(\theta')$**：一定要与 (a)(b) 的写法一致，否则 k 变 1/k、方向全反。
3. **离散情形 α 取不到**：二项/Poisson 的拒绝域只能做到 $P\_{\theta\_0}(X\in C) \le \alpha$；若题目要求“水平恰好 α”，用随机化（例 4.6.4、习题 8.2.12）；若只要求“水平不超过 α”，取使水平最大（≤α）的拒绝域。
4. **复合原假设的水平**： $\alpha = \max\_{\theta\in\omega\_0} \gamma(\theta)$ 不是 $\gamma(\theta\_0)$，必须先证功效单调性（对 $\theta\le\theta\_0$ 取最大在 $\theta\_0$）；证明里漏了这步是 mlr 定理最常见的扣分点。
5. **“最优检验无偏”的证明**：推论 8.1.1 只说明功效 $\ge\alpha$；不要与“无偏估计”混为一谈（无偏估计是 $E{\hat{\theta}}=\theta$，无偏检验是 $\text{功效}\ge\alpha$）。
6. **mlr 定理对“递增型”的套用**：`g` 递增时拒绝域是 $Y\le c$（不是 $Y\ge c$）；指数族里 $p(\theta)$ 递增还是递减要现算（表 §3.9 的 $Exp(rate \theta)$ 就是递减）。
7. **H0 的写法**： $H\_0: \theta\le\theta\_0$ 与 $H\_0: \theta=\theta\_0$ 在 UMP 定义里不同（前者是复合原假设，水平取 sup）；使用 mlr 定理时先确认原假设是复合的。
8. **只对充分统计量感兴趣**：最优检验一定是充分统计量的函数（§3.5）；如果算出的拒绝域依赖样本其他细节，八成算错。
9. **“接受 H0”**：只能说“不拒绝 H0”。

**易混对照**

| A | B | 区别 |
|---|---|---|
| MP 检验（最优临界域） | UMP 检验 | MP：简单 vs 简单的“水平 α 最优势”；UMP：对复合备择里每个简单假设都同时最优 |
| 水平 α | 功效 γ(θ) | α：H0 真时拒绝的概率（上限 $\max\_{\omega\_0}$）；功效：给定 θ 时拒绝的概率（对 H1 越大越好） |
| 第 I 类错误 α | 第 II 类错误 β | $\beta(\theta)=1-\gamma(\theta)$； $\alpha+\beta$ 不能同时最小，但可加权最小（注 8.1.2） |
| 无偏检验 | 无偏估计 | 前者 $\gamma(\theta)\ge\alpha (\theta\in\omega\_1)$；后者 $E{\hat{\theta}}=\theta$ |
| mlr | 指数族 | 指数族（p(θ) 单调）⇒ mlr ⇒ UMP 存在；反过来 mlr 不一定是指数族（如 Uniform 族） |
| 单侧备择 | 双侧备择 | 单侧 + mlr ⇒ UMP 存在；双侧通常无 UMP（例 8.2.3），改用 LR 检验（8.3） |
| $Y\ge c$ 拒绝 | $Y\le c$ 拒绝 | 取决于 mlr 的单调方向（g 递减 ⇒ 拒绝大 Y） |

---

## 6. 自测（合上笔记先写，再对要点）

**A. 默写证明**

1. 写出定义 8.1.1 与定理 8.1.1（NP 引理）的完整证明（连续型），标出“哪里用了水平相同”。
2. 证明推论 8.1.1（最优检验无偏），并解释为什么“抛硬币检验”是一个合法的水平 α 检验。
3. 证明注 8.1.2（ $d\_1\alpha+d\_2\beta$ 最小 ⇔ NP 临界域， $k=d\_2/d\_1$）。
4. 写出并证明 mlr 定理（ $H\_0: \theta\le\theta\_0$ vs $H\_1: \theta>\theta\_0$，g 递减），尤其写清第 (iii) 步“复合原假设的水平 = α”。
5. 推导正则指数族的 mlr（ $p(\theta)$ 递增，统计量 $\Sigma K(X\_i)$），并写出两个单侧方向的拒绝域。

**B. 计算**

6. $X\_1,\ldots,X\_n \sim \quad N(\theta,4)$， $H\_0: \theta=0$ vs $H\_1: \theta=1$， $n=16, \alpha=0.05$：求 MP 检验的临界值与功效。
7. $X\_1,\ldots,X\_n \sim \quad Exp(rate \theta)$， $H\_0: \theta=2$ vs $H\_1: \theta>2$：证明 $\Sigma X\_i$ 有 mlr，写出 UMP 拒绝域； $n=5, \alpha=0.05$ 时临界值由什么分布定？
8. $X\_1,\ldots,X\_n \sim \quad N(0,\theta)$， $H\_0: \theta=1$ vs $H\_1: \theta\ne1$，说明为什么不存在 UMP 检验。
9. 二项 $n=5$， $H\_0: \theta=1/2$ vs $H\_1: \theta=3/4$：验证例 8.1.1 中 α=6/32 时 $C=\lbrace 4,5\rbrace$ 最优、功效 `648/1024`。
10. 泊松 $n=10$， $H\_0: \theta=0.1$ vs $H\_1: \theta=0.5$，拒绝域 $\Sigma x\_i\ge3$：求 α 与功效。

**答案要点**

1. 见 §2.3：拆分 $C\cap A^c$、 $A\cap C^c$ → 逐块用 (a)(b) → $(1/k)(\int\_C L(\theta')-\int\_A L(\theta'))=(1/k)(\alpha-\alpha)=0$；水平相同用在最后一步。
2. 见 §2.5：抛硬币正面拒绝 ⇒ 对 θ′ 与 θ″ 拒绝概率都是 α ⇒ 水平 α、功效 α；最优检验的功效 ≥ 任何水平 α 检验的功效 ⇒ $\gamma\_C(\theta'')\ge\alpha$。
3. 见 §2.6： $d\_1\alpha+d\_2\beta = d\_2 + \int\_C\lbrack d\_{1L}(\theta')-d\_{2L}(\theta'')\rbrack$，把负的被积函数点收进 C ⇒ 比值 $<d\_2/d\_1=k$，即 NP。
4. 见 §3.7：第 (i) 步 NP + g 递减 ⇒ $\lbrace Y\ge c\rbrace$ 且 c 与 $\theta''$ 无关；第 (ii) 步对所有 $\theta''>\theta\_0$ 最优；第 (iii) 步用推论 8.1.1 得 $\gamma\_Y$ 单调不减 ⇒ $\max\_{\theta\le\theta\_0}\gamma\_Y(\theta)=\gamma\_Y(\theta\_0)=\alpha$。
5. 见 §3.9： $L(\theta\_1)/L(\theta\_2)=\exp\lbrack (p(\theta\_1)-p(\theta\_2))\Sigma K+(n)(q(\theta\_1)-q(\theta\_2))\rbrack$， $\theta\_1<\theta\_2$ 时系数 $<0$ ⇒ 关于 $\Sigma K$ 递减； $H\_0: \theta\le\theta\_0$ 拒绝 $\Sigma K\ge c$， $H\_0: \theta\ge\theta\_0$ 拒绝 $\Sigma K\le c$。
6. $\Lambda=\exp\lbrack -\Sigma x\_i + n/2\rbrack$（σ²=4 时 ÷4： $\Lambda=\exp\lbrack -(1/4)\Sigma x\_i + n/8\rbrack$），拒绝 ${\bar{X}}\ge c$； ${\bar{X}}\sim N(0, 4/16=1/4)$（sd=0.5）， $c=0.5\times1.6449=0.8225$；功效 $P\_{\theta=1}({\bar{X}}\ge0.8225)=1-\Phi((0.8225-1)/0.5)=\Phi(0.355)=0.639$。
7. $\theta\_1<\theta\_2$： $L(\theta\_1)/L(\theta\_2)=(\theta\_1/\theta\_2)^n \exp\lbrack -(\theta\_1-\theta\_2)\Sigma x\_i\rbrack$（因为 $p(\theta)=-\theta$， $p(\theta\_1)-p(\theta\_2)>0$）⇒ 关于 $\Sigma x\_i$ 递增 ⇒ 递增 mlr； $H\_1: \theta>\theta\_0$ 拒绝 $\Sigma X\_i\le c$（小 $\Sigma x$ 支持大 θ），c 由 $P\_{\theta=2}(\Sigma X\_i\le c)=0.05$ 定；H0 下 $2\Sigma X\_i\sim \chi^{2}(2n)=\chi^{2}(10)$ ⇒ $c=\tfrac{1}{2}\chi^{2}\_{10,0.05}$。**注意**：这里与 Bernoulli（递减 mlr）方向相反，务必自己推导而不是背方向。
8. 见 §3.10 / 例 8.2.3 的思路： $\theta'>1$ 要 $\Sigma x\_i^{2}\ge c\_1$， $\theta'<1$ 要 $\Sigma x\_i^{2}\le c\_2$，相反 ⇒ 不存在。
9. 取 `{4,5}`：Γ(4,5)=405+243=648/1024；`{0,1}` 功效 $(1+15)/1024=16/1024$，`{0,4}`=`406/1024`，`{1,5}`=`258/1024`，`{4,5}` 最大 ✓；α= $(160+32)/1024=6/32$。
10. α= $1-e^{-1}(1+1+1/2)\approx0.0803$；功效= $1-e^{-5}(1+5+25/2)\approx0.8753$。

---

## 7. 复习顺序建议（本章 30 分钟版）

1. 先背 **定义 8.1.1 + 定理 8.1.1 陈述**，再默写证明 2 遍（§2.3 五段式）。
2. 背 **推论 8.1.1 的抛硬币证明**（3 行）与 **注 8.1.2**（3 行）。
3. 背 **定义 8.2.1 + 定义 8.2.2**，默写 **mlr ⇒ UMP 定理证明**（三步），重点检查第 (iii) 步。
4. 过 **例 8.1.1/8.1.2/8.2.2/8.2.3/8.2.5**，然后做 §2.9/§3.11 的习题速解表（遮住右列）。
5. 最后用 §6 自测的 A 组默写、B 组计算收尾。
