# 信息论精讲（二）：AEP、熵率与数据压缩

> **对应内容**：教材第 3、4、5 章；课件第 4、6、7、8 讲与第 12 讲（习题课 2）；作业 exe2-1 的 3.5、exe3、exe4、exe5、exe7 的 5.40。
> **约定**：log 以 2 为底，单位 bit。 $p(x^n) = \prod\_{i=1}^n p(x\_i)$。

---

## 第一部分：渐近均分性（AEP，第 3 章）

### 1.1 要解决的问题

对一个 i.i.d. 信源 $X\_1, X\_2, \ldots, X\_n \sim \quad i.i.d. p(x)$，长度为 `n` 的序列共有 $|X|^n$ 个。若每个都分配等长码，需 $n \log|X|$ bit。但真正“典型”出现的序列大约只有 $2^{nH(X)}$ 个，只需约 `nH(X)` bit——**AEP 就是把这句话严格化**。

### 1.2 典型集的定义与三条性质

定义（以 $\epsilon > 0$）：

$$\begin{gathered}
A_\epsilon^{n} = \{ x^n \in X^n : \\
| -(1/n)\cdot\log p(x^n) - H(X) | \le \epsilon \} .
\end{gathered}$$


即“经验自信息的均值落在 $H(X) \pm \epsilon$ 内”的序列集合。

**定理（AEP 的三条性质）** 对充分大的 `n`：

1. （高概率） $P( X^n \in A\_\epsilon^{n} ) \ge 1 - \epsilon$；
2. （个数） $(1-\epsilon)\cdot2^{n(H(X)-\epsilon)} \le |A\_\epsilon^{n}| \le 2^{n(H(X)+\epsilon)}$；
3. （单序列概率）若 $x^n \in A\_\epsilon^{n}$，则

$$2^{-n(H(X)+\epsilon)} \le p(x^n) \le 2^{-n(H(X)-\epsilon)} .$$


**证明**：

- 令 $Y\_i = -\log p(X\_i)$， $Y\_i$ i.i.d.， $E\lbrack Y\_i\rbrack  = H(X)$。由弱大数定律：

$$-(1/n)\log p(X^n) = (1/n)\sum_{i=1}^n Y_i \quad \to_P \quad H(X) ,$$


即对任意 $\epsilon>0$，`n` 充分大时 $P( |(1/n)\sum Y\_i - H(X)| \le \epsilon ) \ge 1-\epsilon$，这是 1。

- 3 直接由典型集定义取指数。
- 2 的上界： $1 = \sum\_{x^n} p(x^n) \ge \sum\_{x^n\in A} p(x^n) \ge |A|\cdot2^{-n(H(X)+\epsilon)}$ ⇒ $|A| \le 2^{n(H+\epsilon)}$。
  下界： $1-\epsilon \le P(A) = \sum\_{A} p(x^n) \le |A|\cdot2^{-n(H-\epsilon)}$ ⇒ $|A| \ge (1-\epsilon)2^{n(H-\epsilon)}$。

### 1.3 高概率集的最小体积

设 $B\_\delta^{n}$ 是任意满足 $P(B) \ge 1-\delta$ 的序列集合，则对 $\epsilon < \delta$ 且 `n` 充分大：

$$|B| \ge (1-\delta-\epsilon)\cdot2^{n(H(X)-\epsilon)} .$$


证明： $P(A\cap B) \ge P(B) - P(A^c) \ge 1-\delta-\epsilon > 0$，而 `A` 中每个序列概率 ≤ $2^{-n(H-\epsilon)}$，故 $|A\cap B| \ge (1-\delta-\epsilon)2^{n(H-\epsilon)}$，又 $|B| \ge |A\cap B|$。

**含义**：任何高概率集（不一定是典型集）至少含约 $2^{nH}$ 个序列，所以不能靠“挑少数特殊序列”把码表压得更小。

### 1.4 直观例子（为什么典型集不是最可能序列的集合）

取 `X ~ Bernoulli(0.11)`，则 $H(X) \approx 0.5$ bit。全零序列 `000…0` 的概率是 $0.89^n = 2^{-0.168n}$，而典型序列的单个概率约 $2^{-0.5n}$——**全零序列比典型序列“更可能”**（大 2^{0.33n} 倍）。但典型集约有 $2^{0.5n}$ 个序列，总概率 → 1；全零序列只有一个，总概率 $0.89^n \to 0$。所以高概率来自“数量多”，不是单个序列概率大。

### 1.5 信源编码定理（AEP 版本）

对 i.i.d. 信源，若允许错误概率趋于 0，则每符号所需的最少平均比特数是 `H(X)`：

- **可达**：只对典型序列编码，需 $n(H+\epsilon)$ 比特；非典型序列直接报错（概率 ≤ ε）。
- **逆命题**：任何可靠编码平均码长 $\ge n(H-\epsilon)$（否则高概率集大小不够）。
- 数学表述： $\lim\_{n\to\infty} (1/n) E\lbrack L\_n\rbrack  = H(X)$。

### 1.6 典型集与“型”方法（了解，第 3 章习题可能涉及）

- 序列 $x^n$ 的**型** $P\_{x^n}(a) = N(a|x^n)/n$：经验频率。
- 型的个数至多 $(n+1)^{|X|}$（多项式级），而每个型层约 $2^{nH(P)}$ 个序列。
- 这给出另一种计数证明 AEP 与第 11 章 Sanov 定理的基础。

### 1.7 例题（exe10 的 3.6 型）

设 $X\_1,X\_2,\ldots$ i.i.d.，密度 `p`。求

$$(p(X_1,\ldots,X_n))^{1/n} \text{的极限。}$$


解：取对数 $(1/n)\ln p(X^n) = (1/n)\sum \ln p(X\_i) \to E\lbrack \ln p(X)\rbrack  = -h(X)$（弱大数定律，设 $E|\ln p(X)|<\infty$）。由连续映射定理：

$$(p(X^n))^{1/n} \to e^{-h(X)} .$$


（比特制即 $2^{-h\_2(X)}$。）

---

## 第二部分：熵率（第 4 章）

### 2.1 定义

对随机过程 $X\_1, X\_2, \ldots$，定义

$$H(X) = \lim_{n\to\infty} (1/n)\cdot H(X_1,\ldots,X_n) ,$$


若极限存在，称为**熵率**（每符号熵）。对平稳过程它总存在。

### 2.2 平稳过程熵率存在性

令

$$a_n = H(X_n | X_1,\ldots,X_{n-1}) , \quad n \ge 2 , \quad a_1 = H(X_1) .$$


**单调性**：对平稳过程，

$$\begin{gathered}
a_{n+1} = H(X_{n+1} | X_1,\ldots,X_n) \\
\le H(X_{n+1} | X_2,\ldots,X_n) \quad \text{（少条件，熵不减）} \\
= H(X_n | X_1,\ldots,X_{n-1}) \quad \text{（平稳性：整体平移到} n\text{）} \\
= a_n .
\end{gathered}$$


所以 $\lbrace a\_n\rbrace$ 单调不增且非负，极限存在，记为 `a`。

**平均收敛**：由链式法则

$$(1/n)H(X_1,\ldots,X_n) = (1/n)\sum_{k=1}^n a_k \to a \quad \text{（}Ces{\text{à}}ro \text{均值）}$$


故平稳过程的熵率总存在，且

$$H(X) = \lim_{n\to\infty} H(X_n | X_1,\ldots,X_{n-1}) .$$


- 对 i.i.d. 过程： $a\_n = H(X\_1)$，故 $H(X)=H(X\_1)$。
- 对确定性过程（ $X\_{n+1}=f(X\_n)$）： $a\_n=0$，熵率为 0。

### 2.3 平稳马尔可夫链的熵率（必考）

设 $X\_n$ 是平稳马尔可夫链，转移矩阵 $P=(P\_{ij})$，平稳分布 $\mu$。则

$$\begin{gathered}
H(X) = H(X_2 | X_1) \\
= \sum_i \mu_i H(P_{i\cdot}) \\
= -\sum_{i,j} \mu_i P_{ij} \log_{2} P_{ij} .
\end{gathered}$$


**证明**：马尔可夫性给出

$$H(X_n | X_1,\ldots,X_{n-1}) = H(X_n | X_{n-1}) ,$$


而平稳性使 $X\_{n-1} \sim \quad \mu$ 对每个 n 相同，所以

$$H(X_n|X_{n-1}) = \sum_i \mu_i H(P_{i\cdot}) .$$


**上界**： $H(X) \le \log|S|$，等号当且仅当每一行 $P\_{i\cdot}$ 都是均匀分布（即 $P\_{ij}=1/|S|$）。

**两步转移注意**： $H(X\_2|X\_1)$ 用的是单步转移；不要与 `H(X)` 的其他量混淆。

**例（两状态链）**：状态 `{0,1}`，转移矩阵

$$\begin{gathered}
P = \lbrack \lbrack 1-\alpha, \alpha\rbrack , \\
\lbrack \beta, 1-\beta\rbrack \rbrack 
\end{gathered}$$


平稳分布

$$\mu = ( \beta/(\alpha+\beta), \alpha/(\alpha+\beta) ) .$$


熵率

$$H(X) = \lbrack \beta/(\alpha+\beta)\rbrack \cdot h_b(\alpha) + \lbrack \alpha/(\alpha+\beta)\rbrack \cdot h_b(\beta) .$$


若 α=β，则 μ 均匀， $H(X)=h\_b(\alpha)$。α=0 或 1（确定切换）给 0。

### 2.4 图上随机游动的熵率（第 6 讲、习题课 2）

设无向连通图 $G=(V,E)$，顶点 i 的度为 $d\_i$。随机游动：每步从当前顶点等概率走到邻居，即

$$P_{ij} = 1/d_i \quad \text{（}\{i,j\}\in E\text{），否则} 0 .$$


- 平稳分布 $\pi\_i = d\_i/(2|E|)$（检查： $(\pi P)\_j = \sum\_{i\sim j} \pi\_i/d\_i = \sum\_{i\sim j} (d\_i/(2E))/d\_i = d\_j/(2E)$）。
- 熵率

$$H(X) = \sum_i \pi_i \log d_i = (1/(2|E|))\cdot\sum_i d_i \log d_i .$$


- 若图 `d`-正则： $\pi$ 均匀， $H(X) = \log d$。
- 星图：中心度数 `k`，k 个叶子度数 1： $\pi\_\text{中心} = 1/2$，每片叶 `1/(2k)`，故 $H = \tfrac{1}{2} \log k$。
- 路径图 vs 星图：度分布越不均匀，`H` 越小（习题课 2 的比较题据此）。

### 2.5 增量独立过程（随机游动的位置）

若 $X\_0=0$， $X\_n = \sum\_{i=1}^n Y\_i$，其中 $Y\_i$ i.i.d. 有形如 $P(Y=+1)=p, P(Y=-1)=1-p$（如“小狗随机游动”，但狗的位置本身不是马尔可夫链）。求熵率：

$$H(X_1,\ldots,X_n) = H(Y_1,\ldots,Y_n) = n h_b(p) .$$


理由： $\lbrace X\_i\rbrace$ 与 $\lbrace Y\_i\rbrace$ 之间是**一一对应**（ $Y\_i = X\_i - X\_{i-1}$， $X\_0=0$），双射不改变熵，所以 $H(X\_1..X\_n) = H(Y\_1..Y\_n) = nH(Y)$，从而

$$H(X) = h_b(p) .$$


注意： $X\_n$ 不是马尔可夫链（位置有记忆），不能套用“马尔可夫链熵率 = Σ $\mu\_i$ H( $p\_i$·)”；要回到差分的独立性。

### 2.6 函数过程的提醒（带 \* 内容）

若 $Y\_n = f(X\_n)$ 是马尔可夫链的函数， $\lbrace Y\_n\rbrace$ 一般**不是**马尔可夫链；其熵率只能按定义或借助更细的状态（把 $X\_n$ 作为隐状态）求。考试若考到会明确提示，记住“函数不一定保 Markov 性”。

### 2.7 常见题型

1. 给转移矩阵求平稳分布 $\mu$ 和熵率 `H`（解 $\mu P=\mu$、 $\sum\mu=1$）。
2. 给图（或具体图名如 3×3 迷宫、星图、完全图）求随机游动熵率和比较大小。
3. 证明平稳过程熵率存在（单调 + Cesàro）。
4. 证明 $H(X) \le \log|S|$；证明某个过程 $H=0$ 或 $H=\log k$。
5. 对“位置过程”用双射 $H(X^n)=H(Y^n)$，不要误用 Markov 公式。

---

## 第三部分：数据压缩（第 5 章）

### 3.1 编码的基本概念

- 信源字母表 `A`，码字母表 `{0,1}`（一般 D 元同理）。
- 码 $C: A \to \lbrace 0,1\rbrace \ast$，`l(x)` 为码字长度；码字不要求等长。
- **唯一可译（UD）**：任意长串码字拼接能唯一恢复原符号串。
- **前缀码（即时码）**：没有码字是另一个码字的前缀；解码时无需看后续即可输出。前缀码一定唯一可译。

### 3.2 Kraft 不等式

**定理**：存在码长为 $l\_1,\ldots,l\_m$ 的二元前缀码 ⇔

$$\sum_{i=1}^m 2^{-l_i} \le 1 .$$


- **必要性**（树）：把码字看作二叉树的叶子，第 `i` 个叶子所在深度 $l\_i$ 对应的节点区间占整棵树的 $2^{-l\_i}$；前缀码的区间两两不交，总和 ≤1。
- **充分性**（构造）：把长度从小到大排序 $l\_1\le\ldots\le l\_m$；先留出「当前深度剩余空间」 $1-\sum\_{j<i}2^{-l\_j}$；条件 $2^{-l\_i}\le \text{剩余}$ 恒可由 Kraft 和归约得到（或按完全二叉树“从浅到深、从左到右”分配叶子，Kraft 和 ≤1 恰好保证不越界）。
- **McMillan 定理**：唯一可译码也满足同一 Kraft 不等式。证明思路：取 n 次扩展码，设最大码长 $l\_{\max}$，唯一可译保证所有长度 n 的拼接码字互不相同：

$$\begin{gathered}
(\sum_i 2^{-l_i})^n = \sum_{(i_1,\ldots,i_n)} 2^{-(l_{i_1}+\ldots+l_{i_n})} \\
= \sum_{m=1}^{n l_{\max}} (\# \text{长为} m \text{的拼接码字})\cdot2^{-m} \\
\le \sum_{m=1}^{n l_{\max}} 2^m\cdot2^{-m} = n l_{\max} .
\end{gathered}$$


对一切 n 成立 ⇒ $\sum 2^{-l\_i} \le 1$。

因此：**唯一可译码的码长也必须满足 Kraft 不等式**；最优码长下界对 UD 码同样成立。

### 3.3 最优前缀码的码长下界

设信源分布 $p\_1,\ldots,p\_m$，码长 $l\_i$，平均码长 $L=\sum p\_i l\_i$。则任何唯一可译码满足

$$L \ge H(p) .$$


**证明（Gibbs 型）**：令 $K = \sum2^{-l\_i} \le 1$，定义 $q\_i = 2^{-l\_i}/K$（概率分布）。则 $D(p\Vert q) \ge 0$：

$$\begin{gathered}
D(p\Vert q) = \sum p_i \log(p_i/q_i) \\
= \sum p_i \log p_i + \sum p_i l_i + \log K \\
= -H(p) + L + \log K .
\end{gathered}$$


因 $\log K \le 0$， $0 \le D$ 推出 $L \ge H(p) - \log K \ge H(p)$。

### 3.4 Shannon 码与存在性上界

取

$$l_i = ⌈ \log_{2}(1/p_i) ⌉ .$$


则 $2^{-l\_i} \le p\_i$，故 $\sum 2^{-l\_i} \le \sum p\_i = 1$，Kraft 条件满足，存在这样的前缀码。且

$$l_i < \log_{2}(1/p_i) + 1 \Rightarrow L < H(p) + 1 .$$


结论：

$$H(p) \le L\ast  < H(p) + 1 ,$$


其中 `L*` 是最优前缀码的平均码长。若 `p` 恰好是**二进分布**（每个 $p\_i = 2^{-k\_i}$），Shannon 码给出 $l\_i=k\_i$， $L=H(p)$（无冗余）。

### 3.5 Huffman 编码

**算法（二元）**：

1. 把概率排成叶子集合；
2. 每次取两个最小概率节点合并，新节点概率为两者之和；
3. 重复直到只剩一个根；
4. 从根到叶路径赋 0/1 即得码字。

**性质**：

- Huffman 码是最优前缀码： $L(Huffman) = L\ast$。
- 最优性证明思路（交换论证）：在某个最优树中，最深的叶子必为兄弟（可调整使然）；且概率最小的两个符号可取作这 deepest 的一对兄弟。把它们缩并成概率和，对 m−1 个符号归纳。
- 码长满足 $L\ast  < H+1$；Huffman 的平均码长可能等于 `H`（二进分布）也可能大于 `H`。
- 注意：Huffman 树的形状不唯一（合并次序、0/1 分配可不同），但最小平均码长唯一。

**例 1（二元 Huffman 计算）**： $p = (0.4, 0.2, 0.2, 0.1, 0.1)$。

$$\begin{gathered}
\text{合并} 0.1+0.1=0.2 \to \text{概率} \lbrack 0.4, 0.2, 0.2, 0.2\rbrack  \\
\text{合并} 0.2+0.2=0.4 \to \lbrack 0.4, 0.4, 0.2\rbrack  \\
\text{合并} 0.2+0.4=0.6 \to \lbrack 0.4, 0.6\rbrack  \\
\text{合并} 0.4+0.6=1
\end{gathered}$$


取出的一个码长分配：`0.4` 长 1；另两个 `0.2` 长 3；两个 `0.1` 长 3，即码长 `(1,3,3,3,3)`（或其它同构分配），平均

$$\begin{gathered}
L = 0.4\times1 + (0.2+0.2+0.1+0.1)\times3 = 0.4 + 1.8 = 2.2 \,\text{bit} . \\
H = 2.1219 \,\text{bit} \quad \Rightarrow \text{冗余} \approx 0.078 \,\text{bit} .
\end{gathered}$$


**例 2（100 个等概率符号，习题课 2）**：

若用二元前缀码且要求最优，码长只能是 $⌊\log100⌋=6$ 或 `7`。设长 6 的有 `a` 个，长 7 的有 $100-a$ 个。Kraft 取等：

$$\begin{gathered}
a\cdot2^{-6} + (100-a)\cdot2^{-7} = 1 \\
\Rightarrow (2a + 100 - a)/128 = 1 \\
\Rightarrow a = 28 .
\end{gathered}$$


所以 **28 个长 6、72 个长 7**；平均码长

$$L = (28\times6 + 72\times7)/100 = (168+504)/100 = 6.72 \,\text{bit} ,$$


而 $H = \log\_{2}100 \approx 6.6439 \thinspace \text{bit}$， $L-H\approx0.076$，符合 $L<H+1$。

**例 3（多数消息码长为 1 的判据，习题课 2）**：若 $p\_1 > 2/5$，证明最可能消息的 Huffman 码长必为 1。直观：第一次合并的最小两概率之和 ≤ 1− $p\_1$ < 3/5；要使 $p\_1$ 不与别人合并，只需在最后一步剩下 $p\_1$ 与其余总概率；若其余合并后的“树”在最后和 $p\_1$ 合并，则 $p\_1$ 长 1。用反证：若 $p\_1$ 不在根的直接孩子，它的深度 ≥2，则存在两棵子树在根下；可推出某子树概率 > $p\_1$ 与最优性矛盾（严格证明见课件/习题课）。**应用**：exe12 的 5.17(b) 中几何分布 $p\_i=0.9\cdot0.1^{i-1}$ 的最大符号 $p\_1=0.9>2/5$，剥离一位后剩余条件分布同型，递归得 $l\_i=i$。

### 3.6 Shannon 码、Shannon–Fano–Elias 码与算术编码

- **Shannon 码**： $l\_i = ⌈\log(1/p\_i)⌉$ 可达 $L<H+1$。
- **Shannon–Fano–Elias 码**：取累积概率区间中点 $F\_i = \sum\_{j<i} p\_j + p\_i/2$ 的二进制展开前 $l\_i=⌈\log(1/p\_i)⌉+1$ 位；可证明 $L < H+2$；它是算术编码的“单符号版”。
- **算术编码**：把整个消息 $x^n$ 映射到累积概率区间 $\lbrack F(x^n), F(x^n)+p(x^n))$ 中的二进制小数；用约 $⌈-\log p(x^n)⌉+2$ 位表示；对长块达到 `H(X)` 附近，是块编码的实用实现。
- **Lempel–Ziv（LZ）**：基于重复片段的字典压缩（LZ77/LZ78），对平稳信源渐近最优；了解思想即可。

### 3.7 块编码与信源编码定理

对 i.i.d. 信源 $X\_1,\ldots,X\_n$，把**长度为 n 的块**当作一个超级符号编码：

$$L_n = \text{块码的平均码字长度；}H(X^n)=nH(X) .$$


由前缀码界：

$$\begin{gathered}
nH(X) \le L_n < nH(X) + 1 \\
\Rightarrow H(X) \le L_n/n < H(X) + 1/n \to H(X) .
\end{gathered}$$


所以**每符号平均码长趋于熵**；冗余可压到任意小（代价是块长 n 增大、复杂度和延迟增加）。

### 3.8 常见题型与易错点

| 题型 | 做法 |
|---|---|
| 判断前缀码/唯一可译码 | 画二叉树；或检查前缀；UD 用 Sardinas–Patterson（了解） |
| 判断长度组合是否可行 | 算 Kraft 和 $\sum2^{-l\_i}$ 与 1 比较 |
| 构造 Huffman 码、求 L | 每次合并最小两个；逐层标 0/1；按 $L=\sum p\_i l\_i$ 算 |
| 证明 $L\ge H$ | 构造 $q\_i=2^{-l\_i}/K$，用 $D(p\Vert q)\ge0$ |
| 粗略上界 $L<H+1$ / $L<H+2$ | Shannon 码 / SFE 码 |
| 给定块长 n，求最小平均长度 | 用 $H(X^n)\le L<nH(X^n)+1$ 夹逼 |
| 等概率 M 个符号的最优码长 | 码长差 ≤1；解 Kraft 等式 $a/2^k+(M-a)/2^{k+1}=1$ |
| 判断“二进分布” | 每个 $p\_i$ 是 $2^{-k}$ 则 $L=H$ |

**易错点**：

- 前缀码 ≠ 等长码；前缀码必然 UD，但 UD 不一定是前缀码（存在非前缀的 UD 码，如 `{0,01,11}` 经检查是 UD 但非前缀）。
- Kraft 不等式对 UD 码成立（McMillan），所以不要误以为“非前缀可以突破 $L\ge H$”。
- Huffman 构造中“合并最小两个”是贪心；如果不合并最小两个（如按顺序两两合并），得到的平均长度可能更大。
- 块编码的 $L\_n/n\to H$ 是“每符号码长”，不是“码长/总块数”。
