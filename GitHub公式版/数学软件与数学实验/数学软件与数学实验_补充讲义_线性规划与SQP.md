# 数学软件与数学实验：补充讲义整理（线性规划 · SQP）

> **来源**：
> 1. 老师补充讲义《线性规划：单纯形法、敏感性分析与对偶》（2026-11-09，XeTeX 12 页）；
> 2. 老师补充讲义《SQP 中线性项为何可以写成 ∇f( $x\_k$)ᵀd 的说明》（2026-11-15，3 页）；
> 3. 手写笔记「对偶的对偶是原问题」（华为笔记截图，`数学实验_202611161627_51181 2.jpg`）。
> **用途**：配合《数学软件与数学实验\_作业详解\_13次.md》的第 8 次作业（P195 第 1(1)，要求用判别公式求一次进基出基）与第 9 次作业（P220 第 3(2)，fmincon/SQP 求约束 NLP）；也补足《数学实验精讲\_1》第 7 节“线性规划”的公式细节。
> **记号**： $c\_B$（基变量费用）、 $A\_B$（基矩阵）、 $p\_k$（A 的第 k 列）、 $r\_k$（检验数/减少费用）、 $\lambda$（对偶变量）； $x\ge0$ 为分量非负。

---

## 1. 标准型与标准化

教材 / 讲义的标准型（(S)）：

$$\begin{gathered}
\min z = c^{T}x \\
s.t. \quad Ax = b, \quad A \in R^{m\times n}, \quad \mathrm{rank}(A) = m < n \\
x \ge 0
\end{gathered}$$


等价变换：

| 原始形式 | 化为标准型 |
|---|---|
| `max z` | $\min (-z)$ |
| $a^{T}x \le b$ | 加松弛变量： $a^{T}x + s = b$, $s \ge 0$ |
| $a^{T}x \ge b$ | 减剩余变量： $a^{T}x - s = b$, $s \ge 0$ |
| $x\_j$ 自由（无符号限制） | $x\_j = x\_j^{+} - x\_j^{-}$, $x\_j^{+}, x\_j^{-} \ge 0$ |
| $x\_j \ge l\_j$ | $x\_j = x\_j' + l\_j$, $x\_j' \ge 0$ |

**要点**：标准型有 `m` 个等式约束、`n` 个非负变量， $\mathrm{rank}\thinspace  A = m$（约束无冗余）。

---

## 2. 基、基解、基可行解

把 A 按列分成 $A = \lbrack A\_B \quad A\_N\rbrack$，其中 $A\_B$ 为 `m` 个线性无关列构成的**基矩阵**， $x = (x\_B; x\_N)$。方程 $A\_Bx\_B + A\_Nx\_N = b$。

令**非基变量** $x\_N = 0$，则 $x\_B = A\_B^{-1}b$。

- **基解**： $x\_N = 0$， $x\_B = A\_B^{-1}b$（共 `C(n,m)` 个，可能重合）。
- **基可行解**：基解且 $x\_B = A\_B^{-1}b \ge 0$（分量非负）→ 对应可行域 $\lbrace x : Ax=b, x\ge0\rbrace$ 的**顶点**。
- 若有限最优解存在，则至少有一个最优基可行解（线性函数在凸多面体上的最值在顶点取到）。

**讲义例 1**（后面反复用）：

$$\begin{gathered}
\max z = 3x_{1} + x_{2} \\
s.t. \quad -x_{1} + x_{2} \le 2 \\
x_{1} - 2x_{2} \le 2 \\
3x_{1} + 2x_{2} \le 14 \\
x_{1}, x_{2} \ge 0
\end{gathered}$$


加松弛 $x\_{3},x\_{4},x\_{5} \ge 0$，改 $\min(-z)$：

$$\begin{gathered}
A = \lbrack \lbrack -1, 1, 1, 0, 0\rbrack , \quad b = (2, 2, 14)^{T}, \quad c = (-3, -1, 0, 0, 0)^{T} \\
\lbrack  1,-2, 0, 1, 0\rbrack , \\
\lbrack  3, 2, 0, 0, 1\rbrack \rbrack  \\
\text{列：}p_{1}=(-1,1,3)^{T}, p_{2}=(1,-2,2)^{T}, p_{3}=(1,0,0)^{T}, p_{4}=(0,1,0)^{T}, p_{5}=(0,0,1)^{T}
\end{gathered}$$


几个基的例子：
- $A\_B=\lbrack p\_{3} p\_{4} p\_{5}\rbrack =I$： $(x\_{3},x\_{4},x\_{5})=(2,2,14)$ → $x=(0,0,2,2,14)$，基可行解；
- $A\_B=\lbrack p\_{1} p\_{3} p\_{5}\rbrack$： $(x\_{1},x\_{3},x\_{5})=(2,4,8)$ → $x=(2,0,4,0,8)$，基可行解；
- $A\_B=\lbrack p\_{2} p\_{3} p\_{5}\rbrack$： $(x\_{2},x\_{3},x\_{5})=(-1,3,16)$ → $x=(0,-1,3,0,16)$，基解但不可行。

---

## 3. 检验数（减少费用）与最优性判据

当前基可行解 $x^{(0)} = (x\_B; 0)$， $x\_B = A\_B^{-1}b$，目标值 $z^{(0)} = c\_B^{T}A\_B^{-1}b$。

任意可行解满足 $A\_Bx\_B + A\_Nx\_N = b$，即

$$x_B = A_B^{-1}b - A_B^{-1}A_N x_N$$


代入目标函数：

$$z = c_B^{T}x_B + c_N^{T}x_N = z^{(0)} + \lbrack c_N^{T} - c_B^{T}A_B^{-1}A_N\rbrack  x_N$$


定义**检验数（减少费用）**：

```
r_Nᵀ = c_Nᵀ − c_Bᵀ A_B⁻¹ A_N            （向量形式）
r_k  = c_k − c_Bᵀ A_B⁻¹ p_k   （对任意列 p_k）      (★)
```

并记对偶变量（乘子） $\lambda^{T} = c\_B^{T} A\_B^{-1}$，则 $r\_k = c\_k - \lambda^{T}p\_k$， $r = c - A^{T}\lambda$。

于是 $z = z^{(0)} + r\_N^{T}x\_N$。因为 $x\_N \ge 0$：

- **最优性判据**： $r\_N \ge 0$（对所有非基变量）⇒ 当前基可行解最优（ $z \ge z^{(0)}$）。
- 若某非基 $r\_q < 0$，则增大 $x\_q$ 可使 z 下降 → $x\_q$ 可进基（不是最优）。

**几何/对偶解释**： $r \ge 0 \Leftrightarrow A^{T}\lambda \le c$，即在当前基下对偶可行；单纯形法 = 在“原可行”与“对偶可行”之间迭代。

---

## 4. 进基、出基与最小比值检验

设 $r\_q < 0$，令 $x\_q = \alpha \ge 0$，其余非基变量仍为 0。由上面公式：

$$x_B = A_B^{-1}b - \alpha\cdot A_B^{-1}p_q$$


记方向

$$\begin{gathered}
d_q = ( -A_B^{-1}p_q ; \quad e_q ) \\
x(\alpha) = x^{(0)} + \alpha d_q , \quad z(\alpha) = z^{(0)} + \alpha r_q < z^{(0)}
\end{gathered}$$


**保持可行**：要求 $x\_B(\alpha) = x\_B^{(0)} - \alpha A\_B^{-1}p\_q \ge 0$。记 $d\_B = -A\_B^{-1}p\_q$（即 $x\_B$ 的移动方向），对 $d\_B$ 的负分量 $d\_j < 0$ 有

$$\alpha \le -x_j^{(0)} / d_j$$


故最大可行步长

$$\alpha\ast  = \min_{j\in J_B, d_j<0} ( -x_j^{(0)} / d_j )$$


- 取到最小值的那个基变量**出基**（变为 0）；
- 若所有 $d\_j \ge 0$（ $-A\_B^{-1}p\_q \ge 0$），则任意 α 可行而 $z \to -\infty$ ⇒ **原问题无下界（无界解）**。

**一句话**：进基由“下降”（ $r\_q<0$）决定，出基由“可行”（最小比值）决定。

---

## 5. 讲义例 1 的完整复算（单纯形迭代）

初基 $A\_B=\lbrack p\_{3} p\_{4} p\_{5}\rbrack =I$， $x^{(0)}=(0,0,2,2,14)^{T}$， $c\_B=(0,0,0)$，检验数 $r = c = (-3, -1, 0, 0, 0)$。

**第 1 次旋转**： $r\_{1}=-3$ 最负 → $x\_{1}$ 进基。

$$\begin{gathered}
A_B^{-1}p_{1} = p_{1} = (-1, 1, 3)^{T}, \quad d = -A_B^{-1}p_{1} = (1, -1, -3) \\
\text{比值：}x_{2}/1=2\text{（}j=2\text{）}, x_{3} \text{分量} d_{3}=-3 \to 14/3 \\
\alpha\ast  = \min\{2, 14/3\} = 2 \quad \to x_{4} \text{出基} \\
x^{(1)} = (2, 0, 4, 0, 8)^{T}, \quad z = 3\cdot2 = 6
\end{gathered}$$


**第 2 次旋转**：新基 $A\_B = \lbrack p\_{1} p\_{3} p\_{5}\rbrack$， $c\_B = (-3, 0, 0)$：

$$\begin{gathered}
\lambda^{T} = c_B^{T}A_B^{-1} = (0, -3, 0) \\
r_k = c_k - \lambda^{T}p_k: \quad r = (0, -7, 0, 3, 0)^{T} \quad \to x_{2} \text{进基（}r_{2}=-7\text{）} \\
A_B^{-1}p_{2} = (-2, -1, 8)^{T}, \quad d = -A_B^{-1}p_{2} = (2, 1, -8) \\
x_B^{(1)}=(x_{1},x_{3},x_{5})=(2,4,8)\text{：仅} j=3 \text{有} d_{3}<0 \to \alpha\ast  = 8/8 = 1 \to x_{5} \text{出基} \\
x^{(2)} = (4, 1, 5, 0, 0)^{T}, \quad z = 3\cdot4 + 1 = 13 \quad (-z = -13)
\end{gathered}$$


**第 3 次（收尾）**：基 $A\_B = \lbrack p\_{1} p\_{2} p\_{3}\rbrack$， $c\_B = (-3, -1, 0)$：

$$\begin{gathered}
A_B^{-1} = \lbrack \lbrack 0, 1/4, 1/4\rbrack , \\
\lbrack 0, -3/8, 1/8\rbrack , \\
\lbrack 1, 5/8, 1/8\rbrack \rbrack  \\
\lambda^{T} = c_B^{T}A_B^{-1} = (0, -3/8, -7/8) \\
r_{4} = 0 - \lambda^{T}p_{4} = 3/8 > 0, \quad r_{5} = 0 - \lambda^{T}p_{5} = 7/8 > 0 \\
\text{非基检验数全} \ge 0 \Rightarrow \text{最优。} \\
x\ast  = (4, 1, 5, 0, 0)^{T}, \quad zmax = 13, \quad -z\ast  = -13
\end{gathered}$$


**自检**：把 $x\ast =(4,1,5,0,0)$ 代回： $-4+1+5=2$ ✓， $4-2=2$ ✓， $12+2=14$ ✓； $z=4\cdot3+1=13$ ✓； $b^{T}\lambda = 2\cdot0 + 2\cdot(-3/8) + 14\cdot(-7/8) = -13 = c^{T}x\ast$（对偶最优值相等）✓。

---

## 6. 敏感性分析（最优基不变时）

已知最优基 $A\_B$： $x\_B = A\_B^{-1}b$， $z = c\_B^{T}A\_B^{-1}b$， $\lambda^{T} = c\_B^{T}A\_B^{-1}$。

当前基保持最优的两个条件：

$$\begin{gathered}
A_B^{-1}b \ge 0 \quad \text{（基可行性）} \\
r_N \ge 0 \quad \text{（最优性} / \text{对偶可行性）}
\end{gathered}$$


### 6.1 右端项 b 变化： $b' = b + \Delta b$

检验数不变（不依赖 b），只需检查 $A\_B^{-1}(b+\Delta b) \ge 0$：

$$\begin{gathered}
x_B' = A_B^{-1}(b + \Delta b) = x_B + A_B^{-1}\Delta b \ge 0 \\
z' - z = c_B^{T}A_B^{-1}\Delta b = \lambda^{T}\Delta b = \Sigma \lambda_i \Delta b_i
\end{gathered}$$


$\lambda\_i = \partial z/\partial b\_i$ 称为第 i 个约束的**影子价格（对偶价格、边际价格）**。

**例 1 中只改 b₂**（ $b\_{2}' = 2 + \delta$）： $A\_B^{-1}e\_{2} = (1/4, -3/8, 5/8)^{T}$（上面矩阵第 2 列），故

$$\begin{gathered}
x_B' = (4, 1, 5)^{T} + \delta\cdot(1/4, -3/8, 5/8)^{T} \\
\text{可行性：}4 + \delta/4 \ge 0, \quad 1 - 3\delta/8 \ge 0, \quad 5 + 5\delta/8 \ge 0 \\
\Rightarrow -16 \le \delta \le 8/3, \quad \delta \le 8/3, \quad \delta \ge -8 \quad \Rightarrow \quad -8 \le \delta \le 8/3 \\
\Delta z = \lambda_{2}\delta = -(3/8)\delta
\end{gathered}$$


### 6.2 非基变量费用系数变化： $c\_k' = c\_k + \Delta c\_k$

只有 $r\_k' = r\_k + \Delta c\_k$ 变化；保持最优需 $r\_k + \Delta c\_k \ge 0$。此时 $x\_k=0$，**最优解与最优值都不变**（只影响"如果让它进基是否值得"）。例 1：如 $x\_{4}$ 的 $r\_{4}=3/8$，则 $\Delta c\_{4} \ge -3/8$ 时最优基不变。

### 6.3 基变量费用系数变化： $c\_B \to c\_B'$

$$\lambda'^{T} = c_B'^{T}A_B^{-1}, \quad r_N' = c_N - A_N^{T}A_B^{-T}c_B'$$


保持最优需 $r\_N' \ge 0$；若最优解不变，则

$$\Delta z = x_k\ast  \cdot \Delta c_k \quad \text{（仅基变量} x_k \text{的系数变了} \Delta c_k\text{）}$$


**例 1： $c\_{2}' = -1 + \delta$**（ $x\_{2}\ast =1$ 是基变量）：

$$\begin{gathered}
\lambda' = \lambda + \delta\cdot(A_B^{-1} \text{的第} 2 \text{行}) = (0, -3/8, -7/8) + \delta(0, -3/8, 1/8) \\
r_{4}' = 3/8 + 3\delta/8 \ge 0 \Rightarrow \delta \ge -1 \\
r_{5}' = 7/8 - \delta/8 \ge 0 \Rightarrow \delta \le 7 \\
\Rightarrow -1 \le \delta \le 7\text{；此范围内} x\ast  \text{不变，}\Delta z = x_{2}\ast \cdot\delta = \delta
\end{gathered}$$


### 6.4 约束矩阵 A 变化

若变化涉及基矩阵 $A\_B$（某基列或非基列进入基），**必须重新计算** $A\_B^{-1}$，再检查 $A\_B^{-1}b \ge 0$ 与 $r\_N \ge 0$；仅非基列变化时，只需检查对应 $r\_k$。

**记忆**：b 变 → 查可行性；c 变 → 查检验数；λ 是 b 的影子价格；基变量 c 变会改最优值。

---

## 7. 对偶问题与对偶理论

### 7.1 定义

原问题（标准型）：

$$(P) \quad \min c^{T}x \quad s.t. \quad Ax = b, \quad x \ge 0$$


对偶问题（ $\lambda \in R^m$ 自由）：

$$(D) \quad \max b^{T}\lambda \quad s.t. \quad A^{T}\lambda \le c$$


（由 $A^{T}\lambda \le c$ 与 $x \ge 0$ 得 $x^{T}A^{T}\lambda \le x^{T}c$，而 $x^{T}A^{T}\lambda = (Ax)^{T}\lambda = b^{T}\lambda$，故 $b^{T}\lambda \le c^{T}x$：对偶可行的 $b^{T}\lambda$ 是原问题最优值的下界。）

### 7.2 弱对偶与强对偶

- **弱对偶**：任意原可行 x、对偶可行 λ， $b^{T}\lambda \le c^{T}x$。
- 若存在可行 x, λ 使 $b^{T}\lambda = c^{T}x$，则两者均最优。
- **强对偶**：取最优基， $\lambda^{T} = c\_B^{T}A\_B^{-1}$，则 $A^{T}\lambda \le c$（因 $r=c-A^{T}\lambda \ge 0$），且 $b^{T}\lambda = c\_B^{T}A\_B^{-1}b = c^{T}x\ast$ ⇒ $\min(P) = \max(D)$。
- 互补松弛（见 §8）。

**检验数 = 对偶松弛**： $r = c - A^{T}\lambda \ge 0$ 即对偶可行；单纯形法保持"原可行（基可行解）"，终止时达到"对偶可行"。

### 7.3 对偶的对偶是原问题

结论：对 `(D)` 再取对偶，回到 `(P)`。完整推导见 §9（手写笔记），提纲如下：

$$\begin{gathered}
(D) \max b^{T}\lambda, A^{T}\lambda \le c, \lambda \text{自由} \\
\text{化为标准形}: \quad \min -b^{T}\lambda \quad s.t. \quad A^{T}\lambda + s = c, \quad s \ge 0, \quad \lambda = \lambda^{+} - \lambda^{-} \\
\text{记} {\tilde{c}} = (-b; b; 0), \quad y = (\lambda^{+}; \lambda^{-}; s), \quad {\hat{A}} = \lbrack A^{T}, -A^{T}, I\rbrack , \quad {\hat{b}} = c \\
\Rightarrow (DP) \min {\tilde{c}}^{T}y \quad s.t. \quad {\hat{A}}y = {\hat{b}}, \quad y \ge 0 \\
\text{对} (DP) \text{取对偶}: \quad \max c^{T}z \quad s.t. \quad Az \le -b, \quad -Az \le b, \quad z \le 0 \\
\Rightarrow Az = -b, z \le 0 \\
\text{令} z = -x: \quad Az = -b \Rightarrow Ax = b; \quad z \le 0 \Rightarrow x \ge 0; \quad \max c^{T}z = -\min c^{T}x \\
\Rightarrow (P) \min c^{T}x \quad s.t. Ax = b, x \ge 0
\end{gathered}$$


**结构对称**： $A \to A^{T} \to (A^{T})^{T} = A$， $\min \leftrightarrow \max$，约束“= 号” ↔ 对偶变量“自由”，约束“≤” ↔ 对偶变量“≥ 0”，右端 `b` 与 `c` 互换。

### 7.4 对偶的典型用途

1. 给原问题最优值的下界（可行 λ 代入即得）；
2. 由最优基直接读出 $\lambda^{T}=c\_B^{T}A\_B^{-1}$、影子价格与灵敏度；
3. 检验最优性： $r\ge0 \Leftrightarrow A^{T}\lambda\le c$；与原问题互补松弛互相校验；
4. LP 对偶理论（弱/强对偶、互补松弛）是后续灵敏度、割平面、博弈/网络流对偶的基础。

---

## 8. 互补松弛与影子价格

考虑不等式形式： $(P) \min c^{T}x s.t. Ax \ge b, x \ge 0$； $(D) \max b^{T}\lambda s.t. A^{T}\lambda \le c, \lambda \ge 0$。

定义松弛量 $s = Ax - b \ge 0$、 $r = c - A^{T}\lambda \ge 0$。则

$$c^{T}x - b^{T}\lambda = (A^{T}\lambda + r)^{T}x - b^{T}\lambda = \lambda^{T}(Ax - b) + r^{T}x = s^{T}\lambda + r^{T}x$$


最优时由强对偶 $c^{T}x = b^{T}\lambda$，且两项均非负，故

$$r^{T}x = 0, \quad s^{T}\lambda = 0 \quad \Leftrightarrow \quad x_j r_j = 0, \quad s_i \lambda_i = 0$$


即： $x\_j > 0 \Rightarrow r\_j = 0$； $r\_j > 0 \Rightarrow x\_j = 0$； $s\_i > 0 \Rightarrow \lambda\_i = 0$； $\lambda\_i > 0 \Rightarrow s\_i = 0$。

**注意**： $s\_i = 0$（约束活跃）**不**推出 $\lambda\_i > 0$；反之 $\lambda\_i > 0 \Rightarrow \text{约束活跃}$。即

$$\text{非活跃} \Rightarrow \lambda_i = 0\text{；} \quad \lambda_i \ne 0 \Rightarrow \text{活跃；} \quad \text{活跃} ⇏ \lambda_i \ne 0$$


**反例**： $\min x\_{1} s.t. x\_{1} \ge 1, x\_{1} + x\_{2} \ge 1, x\_{1},x\_{2} \ge 0$，在 $x\ast =(1,0)$ 两约束都活跃，但对偶 $\max \lambda\_{1}+\lambda\_{2} s.t. \lambda\_{1}+\lambda\_{2} \le 1, \lambda\_{2} \le 0, \lambda\_{1} \ge 0$ 的解为 $\lambda\ast =(1,0)$： $\lambda\_{2}=0$ 而第二约束活跃。

**标准型 $Ax=b$** 中 $s=0$，互补松弛主要体现为 $r^{T}x = 0$（非基变量要么 r=0、要么 x=0；基变量 x>0 则 r=0）。

**影子价格**：设最优值函数 $v(b) = \min\lbrace c^{T}x : Ax \ge b, x \ge 0\rbrace$。最优基不变时 $\lambda\_i = \partial v/\partial b\_i$；若第 i 约束松弛 $s\_i>0$ 且 $0<\Delta b\_i<s\_i$，则 $v(b+\Delta b\_i e\_i)=v(b)$，故 $\lambda\_i=0$（活跃约束的影子价格也可能为 0，如上例 λ₂）。

---

## 9. 手写笔记：对偶的对偶是原问题（完整推导）

目标：证明 $(P) \min c^{T}x, Ax=b, x\ge0$ 的对偶 $(D) \max b^{T}\lambda, A^{T}\lambda\le c, \lambda \text{自由}$ 的对偶回到 `(P)`。

**第一步：把 (D) 化成标准形**

$$\begin{gathered}
(D) \max b^{T}\lambda \quad s.t. A^{T}\lambda \le c, \quad \lambda \text{自由} \\
\text{化为：}\min -b^{T}\lambda \\
s.t. A^{T}\lambda + s = c, \quad s \ge 0 \\
\lambda = \lambda^{+} - \lambda^{-}, \quad \lambda^{+}, \lambda^{-} \ge 0
\end{gathered}$$


**第二步：写成向量形式**

$$\begin{gathered}
{\tilde{c}} = (-b; b; 0) \quad \text{（分块：对应} \lambda^{+}, \lambda^{-}, s \text{三块）} \\
y = (\lambda^{+}; \lambda^{-}; s) \ge 0 \\
{\hat{A}} = \lbrack A^{T}, -A^{T}, I\rbrack  \quad \text{（}n \times (2m+n)\text{）} \\
{\hat{b}} = c \\
(DP) \quad \min {\tilde{c}}^{T}y \quad s.t. {\hat{A}}y = {\hat{b}}, \quad y \ge 0
\end{gathered}$$


**第三步：对 (DP) 取对偶**

$$(DDP) \quad \max {\hat{b}}^{T}z \quad s.t. {\hat{A}}^{T}z \le {\tilde{c}}, \quad z \text{自由}$$


${\hat{A}}^{T}z = (Az; -Az; z)$，代入约束：

$$\begin{gathered}
Az \le -b \quad \text{（对应} \lambda^{+} \text{块）} \\
-Az \le b \quad \text{（对应} \lambda^{-} \text{块）} \\
z \le 0 \quad \text{（对应} s \text{块）}
\end{gathered}$$


前两式合并 $-b \le Az \le -b$ ⇒ $Az = -b$。

**第四步：令 $z = -x$**（ $x \ge 0$）

$$\begin{gathered}
Az = -b \quad \Rightarrow \quad -Ax = -b \quad \Rightarrow \quad Ax = b \\
z \le 0 \quad \Rightarrow \quad x \ge 0 \\
\max {\hat{b}}^{T}z = \max c^{T}(-x) = -\min c^{T}x
\end{gathered}$$


所以 `(DDP)` 等价于 $\min c^{T}x s.t. Ax=b, x\ge0$，即 `(P)`。**对偶的对偶是原问题**。

**结构对称**： $A \to A^{T} \to (A^{T})^{T} = A$， $\min \leftrightarrow \max$，约束"等号" ↔ 对偶变量"自由"，约束"≤" ↔ 对偶变量"≥0"。

---

## 10. 全章公式链速记卡

$$\begin{gathered}
A_Bx_B + A_Nx_N = b \quad \Rightarrow \quad x_B = A_B^{-1}b - A_B^{-1}A_Nx_N \\
x_N = 0 \quad \Rightarrow \quad x_B = A_B^{-1}b, \quad z^{(0)} = c_B^{T}A_B^{-1}b \\
r_k = c_k - c_B^{T}A_B^{-1}p_k \quad \text{（}= c_k - \lambda^{T}p_k, \lambda^{T} = c_B^{T}A_B^{-1}\text{）} \\
r_N \ge 0 \quad \Rightarrow \quad \text{当前基最优} \\
r_q < 0 \quad \Rightarrow \quad x_q \text{进基} \\
d = (-A_B^{-1}p_q; e_q), \quad \alpha\ast  = \min x_j^{(0)}/(-d_j) (d_j<0) \quad \Rightarrow \quad \text{出基} \\
z(\alpha) = z^{(0)} + \alpha r_q \quad \text{（每步下降} \alpha|r_q|\text{）} \\
\lambda = A_B^{-T}c_B, \quad r = c - A^{T}\lambda \quad \text{（检验数} = \text{对偶松弛）}
\end{gathered}$$

$$\begin{gathered}
\Delta z = \lambda^{T}\Delta b \quad \text{（}b \text{变化的影子价格）} \\
A^{T}\lambda \le c, b^{T}\lambda \le c^{T}x \quad \text{（弱对偶）} \\
\min(P) = \max(D) \quad \text{（强对偶）} \\
\text{对偶的对偶} = \text{原问题} \\
x_j r_j = 0, s_i \lambda_i = 0 \quad \text{（互补松弛）} \\
\text{单纯形法} = \text{在}“\text{原可行}”\text{与}“\text{对偶可行}”\text{之间寻找最优基}
\end{gathered}$$


---

## 11. SQP：为何 QP 子问题的线性项只写 ∇f( $x\_k$)ᵀd

来源：`Matlab教学非线性规划SQP.pdf`。问题：

$$\min f(x) \quad s.t. \quad h_i(x) = 0 (i=1..m), \quad g_j(x) \le 0 (j=1..l)$$


拉格朗日函数（注意 $\lambda\_j \ge 0$）：

$$\begin{gathered}
L(x, \mu, \lambda) = f(x) + \Sigma \mu_i h_i(x) + \Sigma \lambda_j g_j(x) \\
\nabla_x L = \nabla f(x) + \Sigma \mu_i\nabla h_i(x) + \Sigma \lambda_j\nabla g_j(x)
\end{gathered}$$


**第 1 步：在 $x\_k$ 对 L 作二阶近似**（ $d = x - x\_k$）：

$$L(x_k+d, \mu_k, \lambda_k) \approx L(x_k, \mu_k, \lambda_k) + \nabla_x L(x_k, \mu_k, \lambda_k)^{T} d + \tfrac{1}{2} d^{T} G_k d$$


$G\_k$ 是 $\nabla^{2}\_{\mathrm{xx}} L(x\_k, \mu\_k, \lambda\_k)$ 的近似（真 Hessian、BFGS 等）。去掉常数项 $L(x\_k)$ 得 QP 目标

$$\phi_L(d) = \tfrac{1}{2} d^{T}G_k d + \lbrack \nabla f(x_k) + \Sigma \mu_{k,i}\nabla h_i(x_k) + \Sigma \lambda_{k,j}\nabla g_j(x_k)\rbrack ^{T} d$$


**第 2 步：约束一阶线性化**

$$\begin{gathered}
h_i(x_k) + \nabla h_i(x_k)^{T} d = 0 \\
g_j(x_k) + \nabla g_j(x_k)^{T} d \le 0
\end{gathered}$$


对工作集 $W\_k$（把活跃不等式当等式处理）： $g\_j(x\_k) + \nabla g\_j(x\_k)^{T} d = 0$（ $j \in W\_k$）。

**第 3 步：在线性化可行集上，约束项的线性组合变成常数**

对任何满足线性化约束的 `d`：

$$\nabla h_i(x_k)^{T}d = -h_i(x_k), \quad \nabla g_j(x_k)^{T}d = -g_j(x_k) \quad (j \in W_k)$$


代入 $\phi\_L(d)$：

```
φ_L(d) = ½ dᵀG_k d + ∇f(x_k)ᵀd − Σ μ_{k,i} h_i(x_k) − Σ_{j∈W_k} λ_{k,j} g_j(x_k)
         └────────── φ_f(d) ──────────┘   └──────── 与 d 无关的常数 ────────┘
```

后两项不依赖 `d`，所以在同一线性化可行集上

$$\min_d \phi_L(d) \quad \text{与} \quad \min_d \lbrack \tfrac{1}{2} d^{T}G_k d + \nabla f(x_k)^{T}d\rbrack  \quad \text{有相同的最优} d_k$$


因此很多教材把 QP 子问题写成

$$\begin{gathered}
\min_d \quad \tfrac{1}{2} d^{T}G_k d + \nabla f(x_k)^{T} d \\
s.t. \quad h_i(x_k) + \nabla h_i(x_k)^{T}d = 0 \\
g_j(x_k) + \nabla g_j(x_k)^{T}d \le 0
\end{gathered}$$


**结论/易错点**：
1. 并不是"忽略"了约束项 $\Sigma\mu\nabla h + \Sigma\lambda\nabla g$；它们被线性化约束的等式 $\nabla h^{T}d = -h$ 吸收进了常数；
2. 这里只对 `d` 求 `argmin`，常数不影响最优解；
3. 若用真 Hessian $G\_k = \nabla^{2}L$（含乘子项），则 QP 子问题是 L 的二阶 Taylor 近似；用 BFGS/SR1 近似时是拟 Newton SQP；
4. 与 `fmincon` 的联系：`fmincon` 的 `active-set`/`sqp` 算法每步就是解这样的 QP 子问题；作业 9（P220 第 3(2)）里若只给目标函数的梯度/约束梯度（`SpecifyObjectiveGradient`、`SpecifyConstraintGradient`），fmincon 就不用差分，收敛更快；约束 Jacobian 的排布要按"每行一个约束对 x 的偏导"，且 $ceq=\lbrack \rbrack$ 必须占位。

---

## 12. 与课程作业、代码的对应

| 内容 | 对应作业/讲义 | 备注 |
|---|---|---|
| 检验数、进基出基、最小比值 | 作业 8：P195 第 1(1) | 讲义例 1 是 $\max 3x\_{1}+x\_{2}$ 的演示；作业题是等式约束 $Ax=b$ 的 $\min c^{T}x$，用同一公式 $r\_k=c\_k-c\_B^{T}B^{-1}p\_k$ |
| 敏感性分析 | 教材实验 8 选做/了解 | b 的影子价格、c 的允许范围 |
| 对偶、弱/强对偶、互补松弛 | 教材 P195 第 2–4 题（对偶） | 与 `linprog` 的 `lambda` 输出对应 |
| 对偶的对偶（两种证法） | 手写笔记 + 讲义 §9 | 见本文 §9 |
| SQP / QP 子问题 | 作业 9：P220 第 3(2)（fmincon） | 见 `Exercise8_chapter9.m`、`Matlab教学非线性规划SQP.pdf` |
| MATLAB 求解器 | `linprog`、`fmincon`、`quadprog` | `linprog` 默认 `dual-simplex`；`fmincon` 默认 `interior-point`（可改 `sqp`） |
