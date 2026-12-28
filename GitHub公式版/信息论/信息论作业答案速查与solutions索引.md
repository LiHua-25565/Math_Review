# 信息论作业答案速查与 solutions 官方解答索引

> **用途**：配套 `solutions-of-BOOK_ThomasCover.pdf`（Cover & Thomas 第 2 版官方习题解答，413 页，英文；下称 **solutions**）。给出全部 12 次作业（50 道题）的官方解答页码，以及第 1–7 次作业（此前没有单独详解）的答案要点。
> **已有详解**：第 8–9 次见《信息论作业详解\_第8-9次.md》；第 10–11 次见《信息论作业详解\_第10-11次.md》；第 12 次见《信息论作业详解\_第12次.md》。本文件只给页码、要点与纠错，不再抄一遍完整推导。
> **约定**：`log` 默认以 2 为底（bit）； $h\_b(p)$ 为二元熵；`H(p)` 为分布熵。公式全部纯文本 / Unicode。

---

## 1. solutions 文件说明与章起始页

- 标题：\*Elements of Information Theory, Second Edition — Solutions to Problems\*，Thomas M. Cover / Joy A. Thomas，2007-08-23 版；由 `solutions2.dvi` 生成。
- 按教材章末题号编排；**PDF 页 = 印刷页 + 1**（例：PDF 第 48 页页眉是 47）。本文件所有页码都是 **PDF 阅读器页数**（1 起算）。
- 逐章起始 PDF 页（方便直接跳转）：

| 章 | 主题 | 起始 PDF 页 | 章 | 主题 | 起始 PDF 页 |
|---|---|---|---|---|---|
| 1 | 绪论 | 8 | 10 | 率失真 | 242 |
| 2 | 熵、相对熵、互信息 | 10 | 11 | 信息论与统计 | 274 |
| 3 | 渐近均分性 AEP | 50 | 12 | 最大熵 | 308 |
| 4 | 随机过程熵率 | 62 | 13 | 通用信源编码 | 324 |
| 5 | 数据压缩 | 98 | 14 | Kolmogorov 复杂度 | 338 |
| 6 | 博弈与数据压缩 | 140 | 15 | 网络信息论 | 348 |
| 7 | 信道容量 | 164 | 16 | 信息论与投资组合 | 394 |
| 8 | 微分熵 | 204 | 17 | 信息论中的不等式 | 408 |
| 9 | 高斯信道 | 218 |  |  |  |

> 第 1、6、11、13–17 章课程没有留作业，solutions 里同样有全解，可当扩展阅读，不必花时间。

---

## 2. 全部作业题 × 官方解答页码索引（50 题）

| 次 | 题号 | 官方题目标题（英文简写） | solutions PDF 页 | 本地资料 |
|---|---|---|---|---|
| exe1 | 2.10 | Entropy of a disjoint mixture | 16 | 本文 §3 |
| exe1 | 2.12 | Example of joint entropy | 18 | 本文 §3 |
| exe1 | 2.18 | World Series | 24 | 本文 §3 |
| exe1 | 2.23 | Conditional mutual information | 27 | 本文 §3 |
| exe2 | 2.30 | Maximum entropy | 32 | 本文 §3 |
| exe2 | 2.32 | Fano | 33 | 本文 §3 |
| exe2 | 2.40 | Discrete entropies | 37 | 本文 §3 |
| exe2 | 3.5 | Sets defined by probabilities | 53 | 本文 §3 |
| exe3 | 4.12 | Entropy rate of a dog looking for a bone | 73 | 本文 §3 |
| exe3 | 4.19 | Random walk on graph | 83 | 本文 §3 |
| exe3 | 4.22 | 3-D Maze | 86 | 本文 §3 |
| exe4 | 5.3 | Slackness in the Kraft inequality | 99 | 本文 §3 |
| exe4 | 5.8 | Simple optimum compression of a Markov source | 102 | 本文 §3 |
| exe4 | 5.10 | Ternary codes that achieve the entropy bound | 103 | 本文 §3 |
| exe4 | 5.22 | Average length of an optimal code | 113 | 本文 §3 |
| exe5 | 5.25 | Optimal codeword lengths | 116 | 本文 §3 |
| exe5 | 5.34 | Huffman algorithm for tree construction | 128 | 本文 §3 |
| exe5 | 5.38 | Huffman | 131 | 本文 §3 |
| exe5 | 5.43 | Piecewise Huffman | 135 | 本文 §3 |
| exe6 | 7.4 | Channel capacity | 166 | 本文 §3 |
| exe6 | 7.13 | Erasures and errors in a binary channel | 173 | 本文 §3 |
| exe6 | 7.16 | Encoder and decoder as part of the channel | 183 | 本文 §3 |
| exe6 | 7.32 | Random “20” questions | 198 | 本文 §3 |
| exe7 | 5.40 | Code rate | 133 | 本文 §3 |
| exe7 | 7.8 | The Z channel | 169 | 本文 §3 |
| exe7 | 7.11 | Time-varying channels | 171 | 本文 §3 |
| exe7 | 7.34 | Capacity | 200 | 本文 §3 |
| exe8 | 8.1 | Differential entropy | 204 | 《第8-9次》8.1 |
| exe8 | 8.2 | Concavity of determinants | 205 | 《第8-9次》8.2 |
| exe8 | 8.8 | Channel with uniformly distributed noise | 210 | 《第8-9次》8.8 |
| exe8 | 8.9 | Gaussian mutual information | 211 | 《第8-9次》8.9 |
| exe9 | 12.14 | Maximum entropy | 317 | 《第8-9次》12.14 |
| exe9 | 9.2 | The two-look Gaussian channel | 219 | 《第8-9次》9.2 |
| exe9 | 9.3 | Output power constraint | 220 | 《第8-9次》9.3 |
| exe9 | 9.4 | Exponential noise channels | 221 | 《第8-9次》9.4 |
| exe10 | 9.13 | Feedback capacity for n=2 | 230 | 《第10-11次》9.13 |
| exe10 | 9.15 | Discrete input continuous output channel | 231 | 《第10-11次》9.15 |
| exe10 | 9.16 | Gaussian mutual information（= 8.9 重复题） | 232 | 《第10-11次》9.16（已修正错配） |
| exe10 | 3.6 | An AEP-like limit | 54 | 《第10-11次》3.6 |
| exe11 | 10.2 | Rate distortion function with infinite distortion | 243 | 《第10-11次》10.2 |
| exe11 | 10.7 | Erasure distortion | 249 | 《第10-11次》10.7 |
| exe11 | 10.8 | Bounds on R(D) for squared error distortion | 249 | 《第10-11次》10.8 |
| exe11 | 10.18 | Rate distortion（变换题） | 271 | 《第10-11次》10.18 |
| exe12 | 2.48 | Sequence length | 48 | 《第12次》2.48 |
| exe12 | 4.30 | Markov chain transitions | 93 | 《第12次》4.30 |
| exe12 | 5.17 | Data compression（最优码长） | 109 | 《第12次》5.17 |
| exe12 | 7.18 | Channel capacity（三个矩阵） | 186 | 《第12次》7.18 |
| exe12 | 9.17 | Impulse power | 233 | 《第12次》9.17 |
| exe12 | 10.5 | Uniform source with Hamming distortion | 245 | 《第12次》10.5 |

> 页码核对日期：2026-12-28（用 `pdftotext -layout` 逐题定位，并用题目标题复核）。

---

## 3. 第 1–7 次作业答案要点（共 28 题）

> 每条给：**结论 / 关键公式** + 一句做法或易错点；详细推导点开 solutions 对应页。部分数值已用脚本重算核对。

### 第 1 次（exe1：2.10, 2.12, 2.18, 2.23）

**2.10 混合分布（disjoint mixture）**（solutions p16）

- `X` 以概率 $\alpha$ 取自 $X\_1$（字母表 `{1,…,m}`），以 $1-\alpha$ 取自 $X\_2$（`{m+1,…,n}`）。
- $H(X) = h\_b(\alpha) + \alpha H(X\_1) + (1-\alpha)H(X\_2)$（把「来自哪一支」这个选择单独拆出来，用链式法则/引入指示变量 $\theta$）。
- 对 $\alpha$ 最大化： $\max\_\alpha h\_b(\alpha)+\alpha H\_1+(1-\alpha)H\_2 = \log(2^{H\_1}+2^{H\_2})$，在 $\alpha\ast  = 2^{H\_1}/(2^{H\_1}+2^{H\_2})$ 达到；故 $2^{H(X)} \le 2^{H(X\_1)}+2^{H(X\_2)}$（“有效字母表大小”次可加）。

**2.12 联合表计算**（solutions p18）

- 联合表： $(0,0)=1/3, (0,1)=1/3, (1,0)=0, (1,1)=1/3$。
- $H(X)=H(Y)=h\_b(2/3)\approx0.9183$ bit； $H(X|Y)=H(Y|X)=2/3$ bit； $H(X,Y)=\log 3\approx1.585$ bit； $I(X;Y)=H(Y)-H(Y|X)=H(X)-H(X|Y)\approx0.2516$ bit。
- 易错： $H(X|Y)$ 不是 `H(X)+H(Y)` 的简单差；这里 $Y=0$（概率 1/3）时 `X` 确定、 $Y=1$（概率 2/3）时 `X` 均匀，故 $H(X|Y)=(2/3)\cdot1=2/3$。

**2.18 World Series（七局四胜）**（solutions p24）

- 场数 $Y\in\lbrace 4,5,6,7\rbrace$： $P(Y=4)=1/8$、 $P(Y=5)=1/4$、 $P(Y=6)=5/16$、 $P(Y=7)=5/16$（每类序列数：`2, 8, 20, 40`；每条特定序列概率 $2^{-k}$）。
- $H(X)=5.8125$ bit（`X` 为完整胜负序列）； $H(Y)=1.9238$ bit； $H(Y|X)=0$（`Y` 是序列长度，故是 `X` 的函数）； $H(X|Y)=H(X)-H(Y)=3.8887$ bit。
- 校验： $H(X) = H(Y) + H(X|Y)$； $H(X|Y)=\Sigma\_y P(Y=y) \log N\_y$（ $N\_y$ 为场数 `y` 下的序列数， $N\_4=2, N\_5=8, N\_6=20, N\_7=40$）。

**2.23 条件互信息（偶校验约束）**（solutions p27）

- `n` 位二进制，偶数个 `1` 的串等概率 $2^{-(n-1)}$，奇数个 `1` 的串概率 `0`。
- 结论： $I(X\_1;X\_2)=I(X\_2;X\_3|X\_1)=\ldots=I(X\_{n-2};X\_{n-1}|X\_1,\ldots,X\_{n-3})=0$；**最后一个** $I(X\_{n-1};X\_n | X\_1,\ldots,X\_{n-2})=1$ bit。
- 理由：任意 $n-1$ 位独立均匀（似然 $2^{-(n-1)}$），最后一位由奇偶校验唯一确定；故只有「已知前 $n-2$ 位求后两位」时两者完全相关（ $H(X\_n | X\_1,\ldots,X\_{n-2})=1$、 $H(X\_n | X\_1,\ldots,X\_{n-1})=0$）。

### 第 2 次（exe2：2.30, 2.32, 2.40, 3.5）

**2.30 非负整数最大熵（均值约束）**（solutions p32–33）

- $X\in\lbrace 0,1,2,\ldots\rbrace$， $E\lbrack X\rbrack =A>0$：最大熵分布为几何分布 $p\_n = (1/(A+1))\cdot(A/(A+1))^n$， $n=0,1,2,\ldots$。
- 最大熵： $H\_{\max} = (A+1)\log(A+1) - A \log A$ bit（`log` 换 `ln` 即 nat）。
- 做法：设 $q\_n=\alpha\beta^n$、 $\alpha=1/(A+1), \beta=A/(A+1)$，由 $D(p||q)\ge0$ 得 $H(p)\le-\log \alpha-A \log \beta$；等号 $p=q$。
- 自检： $A=1$ ⇒ $p\_n=2^{-(n+1)}$， $H\_{\max}=2$ bit，与 `Geom(1/2)` 的熵一致。

**2.32 Fano 不等式（联合表）**（solutions p33–34）

- 联合表对角 `1/6`、非对角 `1/12`；每行、每列和都是 `1/3`。
- 最优估计 ${\hat{X}}(a)=1, {\hat{X}}(b)=2, {\hat{X}}(c)=3$（最大后验，对角胜出）， $P\_e=1/2$。
- $H(X|Y)=H(1/2,1/4,1/4)=1.5$ bit（每列条件分布都是 `(1/2,1/4,1/4)`）。
- 弱 Fano： $P\_e \ge (1.5-1)/\log 3 \approx 0.3155$；强 Fano（ ${\hat{X}}\in X$）： $H(X|Y) \le h\_b(P\_e)+P\_e \log(|X|-1)=h\_b(P\_e)+P\_e$，代入 $P\_e=1/2$ 右边 $1+0.5=1.5$ 取等，故强 Fano 给 $P\_e \ge 1/2$（可达、精确）。两界对比是本题考点。

**2.40 离散熵**（solutions p37）

- `X~Unif{1,…,8}` ⇒ $H(X)=3$ bit；`Y` 几何 $P(Y=k)=2^{-k}, k\ge1$ ⇒ $H(Y)=2$ bit。
- 变换 $(X,Y) \mapsto (S,D)=(X+Y, X-Y)$ 是一一映射（ $X=(S+D)/2, Y=(S-D)/2$），故 $H(X+Y,X-Y)=H(X,Y)=H(X)+H(Y)=5$ bit（独立）。
- 易错：不要以为两个输出的联合熵会是「两个变量各自熵的和」；是原联合熵的整体搬运。

**3.5 概率定义的集合 $C\_n(t)$**（solutions p53）

- $C\_n(t) = \lbrace  x^n : p(x^n) \ge 2^{-nt} \rbrace$。
- (a) $|C\_n(t)| \le 2^{nt}$： $1 \ge \Sigma\_{C\_n} p(x^n) \ge |C\_n(t)|\cdot2^{-nt}$。
- (b) $P(X^n\in C\_n(t)) \to 1$ 对 $t > H(X)$； $t < H(X)$ 时概率 $\to 0$； $t=H(X)$ 不一定（例：均匀分布时全在集合里，概率恒 1）。由 $-(1/n)\log p(X^n) \to H(X)$（AEP/LNN）得。

### 第 3 次（exe3：4.12, 4.19, 4.22）

**4.12 小狗找骨头（反转概率 0.1 的随机游动）**（solutions p73）

- 位置过程是二阶 Markov：给定前两步 $(X\_{i-2},X\_{i-1})$，下一步由“是否反向”二值决定（概率 0.1），故条件熵 $H\_b(0.1)$。
- $H(X\_1,\ldots,X\_n)=H(X\_0,\ldots,X\_n)=1+(n-1)h\_b(0.1)$ bit（第一步方向 $/\pm$ 各半给 1 bit； $X\_0=0$ 固定）。
- 熵率 $H=h\_b(0.1)\approx0.4690$ bit/步。
- 反向间隔 `S~Geom(0.1)`（ $P(S=s)=0.1\cdot0.9^{s-1}, s\ge1$）， $E\lbrack S\rbrack =10$；从时刻 0 到**首次**反向还要先走一步定方向，期望 `11` 步。

**4.19 图上随机游动**（solutions p83）

- 图：4 个外围节点度数为 `3`，1 个中心节点度数为 `4`；总边数 $E=(4\cdot3+4)/2=8$。
- 平稳分布 $\pi\_i=deg(i)/(2E)$：外围 `3/16`（四个），中心 `1/4`。
- 熵率 $H=\Sigma \pi\_i \log deg(i)=4\cdot(3/16)\log 3+(1/4)\log 4=(3/4)\log 3+1/2\approx1.6887$ bit。
- 互信息 `I(X_{n+1};X_n)=H(X_{n+1})−H(X_{n+1}|X_n)=H(π)−H = 2H(π)−log 16 = 3−(3/2)log 3≈0.6226` bit。

**4.22 3×3×3 迷宫**（solutions p86–87）

- 27 个房间：8 个角（度 3）、12 条棱中点（度 4）、6 个面心（度 5）、1 个中心（度 6）； $E=(8\cdot3+12\cdot4+6\cdot5+1\cdot6)/2=54$。
- 平稳分布 $\pi\_v=deg(v)/(2E)=deg(v)/108$；熵率 $H=\Sigma \pi\_v \log deg(v)=\log 108 - H(\pi) \approx 2.0297$ bit。
- 官方数值 2.03 bit（用自然或比特底数按上下文，取以 2 为底得 2.03）。

### 第 4 次（exe4：5.3, 5.8, 5.10, 5.22）

**5.3 Kraft 严格不等式的后果**（solutions p99）

- 即时码满足 $\Sigma\_i D^{-l\_i} < 1$， $n=\max l\_i$。
- 长度 `n` 的 $D^n$ 个串中，以第 `i` 个码字开头的有 $D^{n-l\_i}$ 个，且因前缀条件互不重叠；总数 $D^n \Sigma D^{-l\_i} < D^n$。故有长度 `n` 的串不以任何码字开头；这些串以及以它们为前缀的更长的串都不能译为码字序列 ⇒ 存在**任意长**的不可译码串。
- 几何图像：码字对应 `D` 进制区间，总长度 $<1$，有区间未被覆盖。

**5.8 Markov 源的逐状态条件码**（solutions p102–103）

- 转移矩阵（行 = 当前状态，列 = 下一状态）：`S1: (1/2,1/4,1/4)`，`S2: (1/4,1/2,1/4)`，`S3: (0,1/2,1/2)`。
- 每状态一套码： $C\_{1}=\lbrace 0,10,11\rbrace$（对 S1,S2,S3）， $C\_{2}=\lbrace 10,0,11\rbrace$， $C\_{3}=\lbrace —,0,1\rbrace$（S1 概率 0 不用码字）；条件期望码长分别为 `1.5, 1.5, 1` bit，恰好等于各行熵 $H(P\_{i\cdot})$。
- 平稳分布 $\mu=(2/9,4/9,1/3)$（解 $\mu P=\mu$）；无条件平均码长 $\Sigma\mu\_i E\lbrack L|C\_i\rbrack =(2/9)(3/2)+(4/9)(3/2)+(1/3)(1)=4/3$ bit/符号。
- 熵率同理 $\Sigma\mu\_i H(P\_{i\cdot})=4/3$ bit/符号，故达到最大压缩（逐状态 Huffman 达到条件熵）。

**5.10 达到熵界的三元码**（solutions p103）

- 前提：`m` 个符号的三元瞬时码，平均长 $L=H(X)/\log\_2 3=H\_3(X)$（达到熵界）。
- (a) 成立只能 $\Sigma\_{3}^{-l\_i}=1$（Kraft 取等）且每个 $p\_i=3^{-l\_i}$（即 $p\_i=3^{-j}$ 型、 $l\_i=-\log\_3 p\_i$）；由 $H-L$ 的非负项逐项为零（ $D(p\Vert r)=0$）得出。
- (b) `m` 必为奇数：完全三叉树每次展开一个叶子增加 2 个叶子（从 1 开始恒为奇数）；或数论： $\Sigma\_{3}^{l\_{\max}-l\_i}=3^{l\_{\max}}$ 为奇数，左边每项为奇数，奇数个奇数之和才是奇数 ⇒ 项数 `m` 为奇数。

**5.22 最优码平均长对概率连续**（solutions p113）

- 任意 `m` 符号二元最优前缀码的码长可限制在 $\le m-1$（满树中每条路径内部节点不重复；`D` 元更短），故候选前缀码**只有有限多个**。
- 固定候选码 `C`， $L(C;p)=\Sigma p\_i l\_i$ 是 `p` 的线性（连续）函数。
- 最优平均长 $L(p)=\min\_C L(C;p)$ 是有限个连续函数的逐点最小值，仍连续；虽然取到最小值的那个码会随 `p` 跳变，但最小值本身不跳。

### 第 5 次（exe5：5.25, 5.34, 5.38, 5.43）

**5.25 最优码长的两个门槛**（solutions p116）

- (a) $p\_1 > 2/5$ ⇒ Huffman 码中 $l\_1=1$。反证：若 $l\_1\ge2$，则无长度 1 码字；三棵一级子树 `C01,C10,C11` 总概率 $1-p\_1<3/5$，其中两棵之和 $<2/5<p\_1$；把这两棵子树与含 $c\_1$ 的 `00…` 子树互换，平均长变短，矛盾。
- (b) $p\_1 < 1/3$ ⇒ $l\_1 \ge 2$。反证：若 $l\_1=1$（设 $c\_1=0$），则 $C\_{10}\cup C\_{11}$ 概率 $1-p\_1>2/3$，至少一棵子树概率 $>1/3>p\_1$；把 `0` 与这棵 `10…` 子树互换可改进，矛盾。
- 用途：第 12 次 5.17(b) 的无限几何分布就靠 (a) 逐层剥离（ $p\_1=0.9>2/5$）。

**5.34 Huffman 树构造（二输入门延迟）**（solutions p128–131）

- 信号 `i` 在时刻 $T\_i$ 可用，门延迟 1；合并树总完成时间 $C(T)=\max\_i(T\_i+l\_i)$（ $l\_i$ 为叶到根深度）。
- 贪心「每次合并最早可用的两个结果」最优（与 Huffman 同构：若 $T\_i<T\_j$ 而 $l\_i<l\_j$，交换可降 `C`；两个最长分支对应最早两输入，可归约为规模减一的问题）。
- 界： $\log\_2(\Sigma\_i 2^{T\_i}) \le C(T) \le \log\_2(\Sigma\_i 2^{T\_i})+1$；即 $\log\_2 \Sigma\_{2}^{T\_i}$ 是本题的「熵类比」（若 $T\_i$ 为整数，把 $2^{T\_i}$ 归一化当概率，就是 Huffman 的 $H \le L < H+1$）。

**5.38 六符号 Huffman（二元与四元）**（solutions p130–131）

- $p=(6,6,4,4,2,2,1)/25$（7 个符号）。
- (a) $D=2$：Huffman 合并顺序 $1+2=3, 2+3=5, 4+4=8, 5+6=11, 6+8=14, 11+14=25$；码长（按官方表序）`(2,2,3,3,3,4,4)`； $L=(6\cdot2+6\cdot2+4\cdot3+4\cdot3+2\cdot3+2\cdot4+1\cdot4)/25=66/25=2.64$ bit（**官方文本写“66/25=2.66”，应作 2.64**）。
- (b) $D=4$：`7≡1 (mod 3)` 不需补零；码长 `(1,1,1,2,2,2,2)`； $L=(6+6+4+2\cdot(4+2+2+1))/25=34/25=1.36$ 四元符号（ $H\_4$ 用 $\log\_4$）。
- 易错：`D` 元 Huffman 需先检查 $(m-1) \bmod (D-1)$，必要时补零概率符号。

**5.43 Piecewise Huffman（先三元后二元）**（solutions p135）

- 码字首位取自 `{A,B,C}`（三元），其后只用 `{0,1}`； $p=(16,15,12,10,8,8)/69$。
- 一组最优码：`a, b1, c1, c0, b01, b00` 分别给 $x\_1,\ldots,x\_6$（按概率降序）；长度（按符号数）`1,2,2,2,3,3`；期望 $=(16+30+24+20+24+24)/69=138/69=2.0$ 个符号。
- 官方备注：这种「分片 Huffman」得到的瞬时码不一定是最优唯一可译码；存在非瞬时、期望符号数更小的唯一可译码（官方只给码表，不要求构造反例）。

### 第 6 次（exe6：7.4, 7.13, 7.16, 7.32）

**7.4 模 11 加性信道**（solutions p166）

- $Y=X+Z \bmod 11$，`Z` 在 `{1,2,3}` 上均匀且与 `X` 独立； $X\in\lbrace 0,\ldots,10\rbrace$。
- $H(Y|X)=H(Z)=\log 3$（与输入分布无关）； $C=\max H(Y)-\log 3=\log 11-\log 3=\log(11/3)\approx1.875$ bit。
- 达到：`X` 在 `{0,…,10}` 上均匀（则 `Y` 均匀， $H(Y)=\log 11$）。

**7.8 Z 信道**（solutions p169）

- 转移 $Q=\lbrack \lbrack 1,0\rbrack ,\lbrack 1/2,1/2\rbrack \rbrack$（ $x=0$ 必出 0； $x=1$ 等可能出 0/1，是“噪声只往一个方向”的非对称信道）。
- 设 $x=P(X=1)$： $H(Y|X)=x\cdot1+(1-x)\cdot0=x$； $H(Y)=h\_b(x/2)$（ $P(Y=1)=x/2$）； $I=h\_b(x/2)-x$。
- 求导： $dI/dx=\tfrac{1}{2}\log((1-x/2)/(x/2))-1=0$ ⇒ $x\ast =2/5$； $C=h\_b(1/5)-2/5\approx0.722-0.4=0.322$ bit。
- 易错：Z 信道不是对称信道；不能用 $\log|Y|-H(row)$。

**7.11 时变 DMC（各时刻 BSC( $p\_i$)）**（solutions p171–172）

- $p(y^n|x^n)=\Pi p\_i(y\_i|x\_i)$， $p\_i$ 为时刻 `i` 的 BSC 交叉概率。
- $\max I(X^n;Y^n)=\Sigma\_{i=1}^n \lbrack 1-h\_b(p\_i)\rbrack$ bit。
- 证明： $I=H(Y^n)-\Sigma H(Y\_i|X\_i) \le \Sigma H(Y\_i)-\Sigma H(Y\_i|X\_i) \le \Sigma (1-h\_b(p\_i))$；每时刻取独立公平 `Bern(1/2)` 输入同时取等。

**7.13 既能出错又能擦除的二元信道**（solutions p173–174）

- 交叉（翻转）概率 $\epsilon$，擦除概率 $\alpha$（ $0\le\epsilon\le1-\alpha$）： $0\to0$ 概率 $1-\alpha-\epsilon$， $0\to1$ 概率 $\epsilon$， $0\to e$ 概率 $\alpha$；`1` 对称。
- 容量： $C = H(\alpha)+(1-\alpha) - H(1-\alpha-\epsilon, \alpha, \epsilon) = (1-\alpha)\cdot\lbrack 1 - h\_b(\epsilon/(1-\alpha))\rbrack$ bit；最优输入为均匀 `(1/2,1/2)`。
- 推导要点： $H(Y) \le H(\alpha)+(1-\alpha)$（先看是否擦除，非擦除部分在 $\pi=1/2$ 时均匀，取等）； $H(Y|X)=H(1-\alpha-\epsilon,\alpha,\epsilon)=H(\alpha)+(1-\alpha)h\_b(\epsilon/(1-\alpha))$；相减。
- 特例： $\alpha=0$ ⇒ $1-h\_b(\epsilon)$（BSC）； $\epsilon=0$ ⇒ $1-\alpha$（BEC）。非对称输入（ $\pi\ne1/2$）不会更优（对称性）。

**7.16 把编码器+译码器算作信道**（solutions p183–185）

- 3 位重复码 `000/111` 在 `BSC(0.1)` 上，按多数译码： $P\_e=3\cdot(0.1)^2\cdot0.9+(0.1)^3=0.028$。
- 新信道是 `BSC(0.028)`：容量 $1-h\_b(0.028)\approx0.8157$ bit/每次新使用，即 $0.8157/3\approx0.2719$ bit/每次原信道使用。
- 原 `BSC(0.1)`： $1-h\_b(0.1)\approx0.531$ bit/次。
- 一般结论：整体看 $W\to X^n\to Y^n\to{\hat{W}}$， $I(W;{\hat{W}}) \le I(X^n;Y^n) \le \Sigma I(X\_i;Y\_i) \le nC$（数据处理 + 无记忆链式上界）；所以把编译码算进去的“新信道”容量不超过原信道每用容量 `C`。

**7.32 随机“二十问”**（solutions p198；同 5.45）

- $X\sim Unif\lbrace 1,\ldots,2^n\rbrace$；每个问题是随机子集 `S`（所有 $2^m$ 个子集等可能，即每元素独立以 `1/2` 入 `S`），答案“是否 $X\in S$”。
- (a) 确定性需 `n` 问（ $m=2^n$ 个等概率对象，Huffman 码长全为 `n`）。
- (b) 两个对象在每个问题上的答案相同的概率为 `1/2`（随机子集同时含两者或同时不含），故 `k` 个问题全同的概率 $2^{-k}$。
- (c) 与对象 1 全同的误对象数期望 $=(m-1)2^{-k}=(2^n-1)2^{-k}$（指示变量求和）。
- (d) $k=n+\sqrt{n}$：期望 $=(2^n-1)2^{-n-\sqrt{n}}\approx2^{-\sqrt{n}}$。
- (e) Markov： $P(\text{存在误对象}) \le E\lbrack \text{误对象数}\rbrack  \to 0$；故 $n+\sqrt{n}$ 个随机问题即以高概率识别 `X`（信息论里“随机编码”的极简版）。

### 第 7 次（exe7：5.40, 7.8, 7.11, 7.34）

**5.40 码率与输出熵率**（solutions p133–134）

- `X` 分布 `(1/2,1/4,1/4)`， $H(X)=1.5$ bit/符号。
- (a) 码 `0, 10, 11`（前缀码，且是 Huffman/二进分布）：拼接得到的 `Z` 是 i.i.d. 公平比特 ⇒ $H(Z)=1$ bit/比特（ $=H(X)/E\lbrack L\rbrack$， $E\lbrack L\rbrack =1.5$）。
- (b) 等长码 `00, 10, 01`：每符号恒 2 bit ⇒ $H(Z)=H(X)/2=0.75$ bit/比特。
- (c) 正常前缀码 `00, 1, 01`： $E\lbrack L\rbrack =(1/2)\cdot2+(1/4)\cdot1+(1/4)\cdot2=7/4=1.75$； $H(Z)=H(X)/E\lbrack L\rbrack =1.5/(7/4)=6/7\approx0.8571$ bit/比特。
- 要点：`H(Z)` 是**每输出比特**的熵率；与 `H(X)`（每信源符号）差因子 `E[L]`（在码可逆/前缀等条件下渐近成立）。

**7.8 Z 信道**（同一题，见第 6 次，solutions p169）： $x\ast =2/5$， $C=h\_b(1/5)-2/5\approx0.322$ bit。

**7.11 时变信道**（同一题，见第 6 次，solutions p171–172）： $\Sigma\lbrack 1-h\_b(p\_i)\rbrack$。

**7.34 并联/组合信道容量**（solutions p199–201）

- 记号：并联两个独立信道 $C=\log(2^{C\_1}+2^{C\_2})$（bit，一次使用选一路）。
- (a) 两个 `BSC(p)` 并联： $2^C=2\cdot2^{1-h\_b(p)}$ ⇒ $C=2-h\_b(p)$（注意这是每「新信道使用」的容量，可超过 1）。
- (b) `BSC(p)` 与单符号信道（容量 `0`）并联： $C=\log(2^{1-h\_b(p)}+1)$。
- (c) 图中有笔误（某个 `p` 应为 `1/2`）；官方说明所有转移概率为 `1/2`：三元信道是对称、每行 `(1/2,1/2,0)` 置换，容量 $\log 3-1$；与之并联的 BSC 容量为 `0`（即 $p=1/2$）。于是 $2^C=2^{\log3-1}+1=3/2+1=5/2$ ⇒ $C=\log(5/2)\approx1.322$ bit。
- (d) $P=\lbrack \lbrack 2/3,1/3,0\rbrack ,\lbrack 0,1/3,2/3\rbrack \rbrack$ 弱对称（每行是 `(2/3,1/3,0)` 的置换，三列和都是 `2/3`）： $C=\log 3 - H(2/3,1/3)=\log 3 - (\log 3 - 2/3)=2/3$ bit。
- 易错：并联（同时只能选一个）≠ 乘积（同时用两个，容量 $C\_1+C\_2$）。

---

## 4. solutions 使用提示与已知笔误

**怎么用**

1. 先按上表查页码，再在 PDF 阅读器输入页码跳转（例如 7.18 → 第 186 页；该页顶部是 7.17 的末尾，7.18 题干在页中段）。
2. 官方解答常省略代数细节（如 5.17(a) 的码表没有算 `L`、7.18(b) 数值排版漏了 `1`），**以自己推导 + 自检为准**；本文件夹的详解已把这些补全。
3. 与本地详解不一致时：先核对题号是否对应（下面的错配就是这么发现的），再核对单位（bit/nat）与归一化。

**已发现的官方笔误（引用时注意）**

| 题 | solutions 页 | 笔误 | 正确写法 |
|---|---|---|---|
| 5.17(a) | 109 | 码表未列平均码长 | $L=96/41\approx2.3415$ bit（由码长 `2,2,2,3,3` 算） |
| 5.38(a) | 131 | $66/25 = 2.66$ | $66/25 = 2.64$ |
| 7.18(b) | 186 | 式 `(7.94)` 排成 $\log 3 - \log = 0.58$（漏项） | $\log 3 - 1 \approx 0.585$ |
| 7.34(c) | 200 | 图中有个 `p` 是排版误字 | 官方自注“all the transition probabilities are 1/2” |
| 9.16 | 232 | 末句把 `I(X;Z)` 误写成 `I(X;Y)` | 应为 $I(X;Z)=-\tfrac{1}{2}\log(1-\rho\_{\mathrm{xy}}^{2}\rho\_{\mathrm{zy}}^{2})$ |
| 10.5 | 245 | 分段写 $D > 1-1/m$ 取 $R=0$ | 端点 $D=1-1/m$ 也取 0，连续 |

**本地旧稿的错配（2026-12-28 已修正）**

- `exe10` 第 3 题是 **9.16 Gaussian mutual information**（官方注明 "Repeat of problem 8.9"），不是「脉冲功率」。旧稿《信息论作业详解\_第10-11次.md》的 9.16 节误写了脉冲功率，等于把 9.17 的题搬到了 9.16。
- 处理：
  1. 《第10-11次》9.16 节已改写为真正的 9.16（联合高斯 Markov 链 → $\rho\_{\mathrm{XZ}}=\rho\_{1}\rho\_{2}$ → $I=-\tfrac{1}{2}\ln(1-\rho\_{1}^{2}\rho\_{2}^{2})$）；
  2. 脉冲功率归位为 **9.17**，完整解答见《信息论作业详解\_第12次.md》9.17 节；
  3. `信息论精讲_3` 的 9.15/9.16 提要、`信息论期末复习提纲.md` 的作业总表同步更新。
- 教训：拿到新素材（solutions）先核对题号与题面；`exe10.pdf` 只有题号，没有题面，容易凭印象配错。

**未留作业但值得了解的章节**

- 第 6 章（博弈、Kelly 判据）：solutions 第 140 页起；
- 第 11 章（信息论与统计：假设检验、Sanov、大偏差）：solutions 第 274 页起；
- 第 13–17 章（通用编码、Kolmogorov 复杂度、网络信息论、投资组合、不等式）：solutions 第 324 页起。
这些不在本学期作业/考试范围内，速查即可。
