# 数理统计 · MATLAB 统计模拟专题复习（独立板块）

> **定位**：把“会手推公式”变成“能用 MATLAB 把统计实验跑出来，并拿理论核对结果”。这是一个独立复习板块，配合 `数理统计期末复习提纲.md` 使用，不挤占主线推导。
> **与期中资料的关系**：期中资料按 4 道固定大题组织（随机变量模拟、MLE/矩估计、密度估计、检验+Bootstrap），并限定“只用 rand、不考 t/χ²/F 分布”。这些是**期中口径**；老师说期末不按这种方式考，所以本文件不押题型，只保留其中可迁移的 MATLAB 模拟能力，并按期末内容重新归类。
> **两种写法**：每类操作尽量同时给“原理版（只用 rand，能手写）”和“常用版（randn、poissrnd 等内置函数）”。是否允许用内置函数/统计工具箱，以期末老师说明为准；**内置函数省时间，原理版防限制**。
> **记号**：`n` 为每组样本量，`R` 为重复次数（Monte Carlo 组数或 Bootstrap 重抽样次数，有些书写 B），`theta0` 为真参数。

---

## 0. 统计模拟的统一流水线（先背这 6 步）

一次“估计量抽样分布”的模拟，本质就是：**固定真值，造 R 组独立样本，每组算一个统计量，看这 R 个统计量的分布**。

1. **设定**：真参数 `theta0`、样本量 `n`、重复次数 `R`（一般 2000～20000）、随机种子 `rng(seed)`。
2. **造样本**：生成 `R` 组、每组 `n` 个 i.i.d. 样本（常用 $R\times n$ 矩阵，一行一组）。
3. **算统计量**：对每组算估计量/检验统计量 `T`（ $R\times1$ 向量）。
4. **汇总**：经验均值、方差、偏差、MSE、分位数、区间覆盖率。
5. **画图**：`histogram(T, 40, 'Normalization','pdf')` 叠加理论密度曲线，写清图例。
6. **对照与结论**：和理论均值/方差/CRLB/渐近正态/名义覆盖率比较；写清 `n, R, seed`。

**核心公式（经验版）**：

$$\begin{gathered}
\text{经验均值} = mean(T) \\
\text{经验偏差} = mean(T) - theta0 \\
\text{经验方差} = var(T) \quad \text{（}MATLAB \text{的} var \text{分母是} R-1\text{）} \\
\text{经验} MSE \quad = mean((T - theta0).^2) = \text{经验偏差}^{2} + \text{经验方差} \text{的样本版本} \\
\text{经验} 2.5\% / 97.5\% \text{分位} = \text{排序后取第} round(0.025R)\text{、}round(0.975R) \text{个} \\
\text{区间覆盖率} = mean(CI \text{包含} theta0) \quad \% \text{重复} R \text{次中覆盖真值的比例}
\end{gathered}$$


**蒙特卡洛误差**： $SE(mean(T)) \approx sd(T)/\sqrt{R}$；覆盖率的标准误 $\approx \sqrt{c(1-c)/R}$。 $R=10^4$ 时覆盖率误差约 0.2%；不要用 $R=50$ 就下结论。

### 0.1 通用模板（循环版 → 向量化版）

```matlab
% 通用模板：R 组模拟 → 统计量 T 的抽样分布
rng(2026);
theta0 = 4;  n = 25;  R = 10000;
T = zeros(R, 1);
for r = 1:R
    X = poissrnd(theta0, n, 1);      % ← 改：生成一组样本（n×1）
    T(r) = mean(X);                  % ← 改：本组统计量
end

bias = mean(T) - theta0;
variance = var(T);
mse = mean((T - theta0).^2);
fprintf('mean=%.4f  bias=%.4f  var=%.4f  mse=%.4f\n', ...
        mean(T), bias, variance, mse);
fprintf('2.5%% / 97.5%% 分位: %.4f / %.4f\n', ...
        qbase(T, 0.025), qbase(T, 0.975));
```

若生成器支持矩阵输入，**向量化版更快**：

```matlab
X = poissrnd(theta0, R, n);     % R 行，每行一组样本
T = mean(X, 2);                 % 按行求均值 → R×1
```

画图时叠理论密度用这个（不依赖工具箱的 `normpdf`）：

```matlab
npdf = @(x, mu, sigma) exp(-0.5*((x - mu)/sigma).^2) ./ (sigma*sqrt(2*pi));
grid = linspace(min(T), max(T), 300)';
histogram(T, 40, 'Normalization', 'pdf'); hold on;
plot(grid, npdf(grid, mean(T), std(T)), 'r-', 'LineWidth', 1.5);
% 若要和“理论分布”比较，把 mean(T)、std(T) 换成理论值
```

两个小工具函数（放在脚本末尾，或单独存 `.m`）：

```matlab
function q = qbase(x, p)
    % 不依赖 quantile/prctile 的分位数：p 是 0~1 的概率
    x = sort(x(:));  N = numel(x);
    idx = max(1, min(N, round(p * N)));
    q = reshape(x(idx), size(p));
end
```

> MATLAB 脚本中的局部函数必须写在文件末尾；只在命令行里粘函数体是不行的。`qbase` 用的是“取第 `round(pN)` 个次序统计量”，够用；有 `quantile` 时可改用它。

---

## 1. 随机数生成：把 rand 变成任意分布

### 1.1 原理版（只用 rand，考场上也不怕限制）

| 目标分布 | 原理 | MATLAB 代码（n 个样本） |
|---|---|---|
| `U(a,b)` | $a+(b-a)U$ | `a + (b-a)*rand(1,n)` |
| $Exp(\lambda)$（λ 为**速率**） | 逆变换 $X=-\ln U/\lambda$ | `-log(rand(1,n))/lambda` |
| $f(x)=k x^{k-1}, 0<x<1$ | $F(x)=x^k$ ⇒ $X=U^{1/k}$ | $rand(1,n).^{1/k}$ |
| `N(0,1)` | Box–Muller（U,V 独立 U(0,1)） | `sqrt(-2*log(U)).*cos(2*pi*V)` |
| $N(\mu,\sigma^{2})$ | $\mu+\sigma Z$ | `mu + sigma*Z` |
| `Bernoulli(p)` | $P(U<p)=p$ | $double(rand(1,n) < p)$ |
| `B(m,p)` | m 个伯努利之和 | $sum(rand(n,m) < p, 2)$（n×1） |
| `Beta(A,B)`（A、B 为正整数） | A+B−1 个 U(0,1) 的第 A 个次序统计量 | $u = sort(rand(A+B-1, M), 1); X = u(A, :)$ |
| 任意有界密度 $f(x), x\in\lbrack a,b\rbrack$ | 接受拒绝法（M ≥ max f） | 见下方代码 |
| 重抽样下标 | 有放回抽 n 个 1..n | `floor(n*rand(1,n)) + 1` |

（表中 `M` 为抽取样本数；代码行的 `n` 为样本量。）

**泊松 $Poisson(\lambda)$：离散逆变换**（累积概率第一次 ≥ U）：

```matlab
function x = poisson_rand(lambda)
    u = rand;  k = 0;  pk = exp(-lambda);  F = pk;
    while u > F
        k = k + 1;
        pk = pk * lambda / k;      % P(X=k) = P(X=k-1)*lambda/k
        F = F + pk;
    end
    x = k;
end
```

**经典 Knuth 写法**（对数连乘：数到第几个事件发生）：

```matlab
k = 0;  pprod = 1;  L = exp(-lambda);
while pprod > L
    k = k + 1;  pprod = pprod * rand;
end
x = k - 1;
```

**接受拒绝法（例： $f(x)=6x(1-x), 0<x<1$）**：`f` 在 $x=1/2$ 处取最大值 $M=1.5$，接受率 $1/\lbrack M(b-a)\rbrack  = 2/3$。

```matlab
function X = rej_beta22(n)
    X = zeros(1, n);  k = 0;
    while k < n                       % 必须 while，不能用 for：被拒的点不产生样本
        Y = rand;                     % 候选点 Y ~ U(0,1)
        if rand < 6*Y*(1-Y)/1.5       % 接受概率 f(Y)/M = 4Y(1-Y)
            k = k + 1;  X(k) = Y;
        end
    end
end
```

### 1.2 常用版（有内置函数时直接省事）

```matlab
rng(2026);                          % 随机种子，保证可复现
X1 = rand(R, n);                    % U(0,1)
X2 = randn(R, n);                   % N(0,1)
X3 = 2 + 3*rand(R, n);              % U(2,5)
```

- 统计工具箱常用：`poissrnd(lam, R, n)`、`binornd(m, p, R, n)`、`betarnd(A, B, R, n)`、`exprnd(mu, R, n)`、`normrnd(mu, sigma, R, n)`。
- **`exprnd(mu)` 的 `mu` 是均值（尺度）**，不是速率：要生成速率 λ 的指数分布，写 `exprnd(1/lambda, R, n)`。这是和概率论记号最容易混的一处。
- 用 `which 函数名` 或 $license('test','Statistics\_{\mathrm{Toolbox}}')$ 先确认本机有没有；没有就用 §1.1 的原理版。

### 1.3 三个基础坑

- **形状**：`rand(1,n)` 是行、`rand(n,1)` 是列；`sum(X,2)` 才会按行求和。`sum(X)` 会把矩阵拉成一个数。
- **下标**：`ceil(n*rand)` 在 $rand=0$ 时给 0 会越界；统一写 `floor(n*rand)+1`。
- **逐元素运算**：点乘 `.*`、点除 `./` 以及元素幂的点号都不能丢； $rand(1,n).^2$ 是逐元素平方， $rand(1,n)^2$ 是矩阵幂（会报错）。

---

## 2. 估计量抽样分布模拟（核心能力）

### 2.1 例一：泊松 MLE 的抽样分布

**推导**： $X\_1,\ldots,X\_n \sim \quad Poisson(\lambda)$ iid， $\ell(\lambda)=\Sigma(x\_i \log \lambda-\lambda-\log x\_i!)$， $\ell'(\lambda)=\Sigma x\_i/\lambda-n=0$ ⇒

$$\begin{gathered}
{\hat{\lambda}} = {\bar{X}} ; \quad E\lbrack {\hat{\lambda}}\rbrack =\lambda , \quad \mathrm{Var}({\hat{\lambda}})=\lambda/n ; \quad I(\lambda)=1/\lambda , \quad CRLB=\lambda/n \\
\text{精确分布：}n{\hat{\lambda}} = \Sigma X_i \sim \quad Poisson(n\lambda) ; \quad \text{渐近：}\sqrt{n}({\hat{\lambda}}-\lambda)/\sqrt{\lambda} \to D N(0,1) \Rightarrow {\hat{\lambda}} \approx N(\lambda, \lambda/n)
\end{gathered}$$


```matlab
rng(1218);
lam0 = 4;  n = 25;  R = 20000;
X = poissrnd(lam0, R, n);             % 每行一组 Poisson(4) 样本；无工具箱用 poisson_rand
lamhat = mean(X, 2);                  % 每组的 MLE：λ̂ = X̄

fprintf('mean=%.4f  var=%.4f  sd=%.4f\n', mean(lamhat), var(lamhat), std(lamhat));
xs = sort(lamhat);
fprintf('经验 2.5%%/97.5%% 分位: %.2f / %.2f\n', xs(round(.025*R)), xs(round(.975*R)));

lo = lamhat - 1.96*sqrt(lamhat/n);    % 代入 λ̂ 的 Wald 区间
hi = lamhat + 1.96*sqrt(lamhat/n);
fprintf('95%% 覆盖率=%.4f\n', mean(and(lo <= lam0, lam0 <= hi)));

histogram(lamhat, 40, 'Normalization', 'pdf'); hold on;
grid = linspace(2, 6, 300)';
plot(grid, npdf(grid, lam0, sqrt(lam0/n)), 'r-', 'LineWidth', 1.5);
xlabel('\lambda 的 MLE'); ylabel('密度'); legend('模拟直方图', 'N(4,0.16)');
```

**本机实跑（MATLAB R2026a，seed=1218，R=20000）**：

| 指标 | 理论 | 实跑 |
|---|---|---|
| 均值 | 4 | 4.0014 |
| 方差 | $\lambda/n=0.16$ | 0.1617 |
| 标准差 | 0.4 | 0.4022 |
| 2.5% / 97.5% 分位（正态近似） | 3.216 / 4.784 | 3.24 / 4.80 |
| Wald 95% 覆盖率 | 0.95（名义） | 0.9432 |

说明：覆盖率略低于 0.95 是正常的——Wald 区间用 ${\hat{\lambda}}$ 代替了 $\lambda$，又有有限样本偏态；不是代码错。改成重复实验看“分布形状”时，直方图与 `N(4,0.16)` 基本吻合。

> **只给 rand 时怎么造 λ̂ 的样本？** 用 §1.1 的 $poisson\_{\mathrm{rand}}$：每组 n 个，再用 `mean`。R 大时循环较慢，可先用内置 `poissrnd`；两者结果一致。

### 2.2 例二：Logistic 位置参数的 MLE（Newton 模拟）

模型 $f(x;\theta)=e^{-(x-\theta)}/(1+e^{-(x-\theta)})^{2}$， $F\_\theta(x)=1/(1+e^{-(x-\theta)})$， $p\_i(t)=F\_t(X\_i)=1/(1+e^{t-X\_i})$。则

$$\begin{gathered}
score\text{：}Z_n(t)=\Sigma(2p_i(t)-1) ; \quad Hessian\text{：}\ell''_n(t)=-2\Sigma p_i(t)(1-p_i(t)) < 0 \\
Newton\text{：}t_{k+1} = t_k - Z_n(t_k)/\ell''_n(t_k) ; \quad \text{初值取中位数} \\
Fisher \text{信息} I(\theta)=1/3 ; \quad {\hat{\theta}} \approx N(\theta, 3/n)\text{（达到} CRLB\text{）}
\end{gathered}$$


```matlab
rng(2026);
theta0 = 2;  n = 500;  R = 2000;
U = rand(R, n);
X = theta0 + log(U./(1-U));          % 逆变换生成 Logistic 样本（每行一组）
t = median(X, 2);                    % Newton 初值：样本中位数（R×1）

for it = 1:50
    p = 1./(1 + exp(t - X));         % R×n；R2016b+ 支持隐式扩展
    Z = sum(2*p - 1, 2);             % score（每行）
    H = -2*sum(p.*(1-p), 2);         % Hessian 对角元（每行）
    t = t - Z./H;                    % Newton 一步
end

fprintf('mean=%.4f  var=%.5f  sd=%.5f  max|score|=%.1e\n', ...
        mean(t), var(t), std(t), max(abs(Z)));
```

**本机实跑（seed=2026，R=2000）**： $mean=2.0006$（理论 2）， $var=0.00573$（理论 $3/500=0.006$）， $sd=0.0757$（理论 0.07746）， $\max|score|$ 约 $5\times10^{-14}$，Newton 收敛。画直方图叠 `npdf(grid, 2, sqrt(3/500))` 即可验证渐近正态。

> 老版本 MATLAB 不支持 `t-X` 的隐式扩展时，把 `t - X` 写成 `bsxfun(@minus, t, X)`，`p.*(1-p)` 不变。

### 2.3 例三：一元线性回归的 β̂ 与区间覆盖率

模型 $Y\_i=\alpha+\beta x\_i+\epsilon\_i$， $\epsilon\_i\sim N(0,\sigma^{2})$， $S\_{\mathrm{xx}}=\Sigma(x\_i-{\bar{x}})^{2}$。有 ${\hat{\beta}}=S\_{\mathrm{xy}}/S\_{\mathrm{xx}}$， $E\lbrack {\hat{\beta}}\rbrack =\beta$， $\mathrm{Var}({\hat{\beta}})=\sigma^{2}/S\_{\mathrm{xx}}$； $s^{2}=RSS/(n-2)$。

```matlab
rng(7);
n = 60;  R = 4000;  alpha = 1;  beta = 2;  sigma = 1.5;
x = linspace(0, 5, n)';  Sxx = sum((x - mean(x)).^2);
bhat = zeros(R, 1);  cover = 0;

for r = 1:R
    y = alpha + beta*x + sigma*randn(n, 1);
    b0 = sum((x - mean(x)).*(y - mean(y))) / Sxx;   % β̂
    a0 = mean(y) - b0*mean(x);                       % α̂
    s2 = sum((y - a0 - b0*x).^2) / (n - 2);          % 无偏 σ̂²
    se = sqrt(s2 / Sxx);
    bhat(r) = b0;
    cover = cover + (abs(b0 - beta) <= 1.96*se);
end

fprintf('mean=%.4f  var=%.4f  理论=%.4f  cover=%.4f\n', ...
        mean(bhat), var(bhat), sigma^2/Sxx, cover/R);
```

**本机实跑（seed=7，R=4000）**： $Sxx=129.2373$， $sigma^2/Sxx=0.01741$；模拟 $mean=2.0005$、 $var=0.0168$、覆盖率 `0.9527`。代码用 1.96 是正态近似；精确区间应把 `1.96` 换成 `tinv(0.975, n-2)`（n=60 时为 2.0017）。

### 2.4 例四：Beta–Bernoulli 后验抽样（整数参数的巧方法）

先验 `Beta(a,b)`，n 次试验 s 次成功 ⇒ 后验 $Beta(a+s, b+n-s)$。后验均值 `(a+s)/(a+b+n)`，方差 $(a+s)(b+n-s)/\lbrack (a+b+n)^{2}(a+b+n+1)\rbrack$。

**不用工具箱的抽样**：若 `A,B` 为正整数，`Beta(A,B)` 抽样 = **$A+B-1$ 个 `U(0,1)` 的第 A 个次序统计量**。本机验证 `Beta(8,4)`：

```matlab
rng(1);
A = 8;  B = 4;  M = 1e5;            % 例：Beta(1,1) 先验 + n=10, s=7 → Beta(8,4)
u = sort(rand(A + B - 1, M), 1);    % 每列是 A+B−1 个 U(0,1)，排序
post = u(A, :);                     % 每列第 A 小 = Beta(A,B) 的一个样本

fprintf('mean=%.4f  var=%.5f\n', mean(post), var(post));
fprintf('95%% CI = [%.4f, %.4f]\n', qbase(post, .025), qbase(post, .975));
```

实跑：均值 0.6666（理论 2/3=0.6667），方差 0.01702（理论 $32/(12^{2}\cdot13)=0.017094$），95% 分位 `[0.3897, 0.8897]`（`betaincinv` 精确值 `[0.3903, 0.8907]`）。有 `betarnd` 时可直接写 $post = betarnd(A, B, 1, M);$；非整数参数只能用 `betarnd` 或反解 `betainc`，不能用次序统计量巧方法。

---

## 3. 密度估计（KDE）的模拟

### 3.1 公式与 MATLAB 函数

正态核 $K(u)=\phi(u)$， ${\hat{f}}\_h(x)=1/(nh) \Sigma \phi((x-X\_i)/h)$。**注意分母是 `nh`**，因为 $\phi$ 的积分为 1。

```matlab
function f = kde_normal(x, X, h)
    % x: m 个网格点（列向量）；X: n 个样本；h: 窗宽
    X = X(:)';  x = x(:);
    f = mean(exp(-0.5 * ((x - X) / h).^2), 2) / (sqrt(2*pi) * h);
end
```

```matlab
rng(1218);
n = 200;  X = randn(n, 1);
xs = linspace(-4, 4, 401)';
hlist = [0.12 0.30 0.80];
labels = {'h=0.12', 'h=0.30', 'h=0.80', '真实 N(0,1)'};

figure; hold on;
for k = 1:numel(hlist)
    plot(xs, kde_normal(xs, X, hlist(k)), 'LineWidth', 1.4);
end
plot(xs, npdf(xs, 0, 1), 'k--', 'LineWidth', 2);
xlabel('x'); ylabel('密度'); legend(labels{:});
```

- 本机实跑（seed=1218）： $trapz(xs, kde\_{\mathrm{normal}}(xs,X,h))$ 对 h=0.12/0.30 均为 `1.0000`，h=0.80 在 `[-4,4]` 上为 `0.9986`（网格截断）； ${\hat{f}}(0)$ 分别约 0.370、0.402、0.315（理论 0.399）。h=0.30 最接近，h=0.12 锯齿、h=0.80 过平滑。
- 最优窗宽阶： $h\_{\mathrm{opt}}(x) ∝ n^{-1/5}$；点态精确式 $h\_{\mathrm{opt}}(x) = \lbrace f(x)R(K)/\lbrack f''(x)\rbrack ^{2}\rbrace ^{1/5} n^{-1/5}$，其中 $R(K)=1/(2\sqrt{\pi})$。经验公式（正态参考） $h \approx 1.06 {\hat{\sigma}} n^{-1/5}$。
- 有统计工具箱可用 `ksdensity(X, xs, 'Bandwidth', h)`；但不同版本/参数下的核缩放可能不同，考试答题以手写核公式为准。

### 3.2 别把“邻域法”和“高斯核”的分母混了

期中资料里的邻域频数法

$${\hat{f}}(x) = \#\{i : |X_i - x| \le h\} / (2nh)$$


其实是**均匀核** $K(u)=\tfrac{1}{2}\cdot1\lbrace |u|\le1\rbrace$ 的核估计： $1/(nh)\Sigma K((x-X\_i)/h) = N(x)/(2nh)$。所以：

- 均匀核（窗口半径 h，总宽 2h）：分母 `2nh`；
- 高斯核（标准差 h， $\phi$ 积分为 1）：分母 `nh`；
- 两者都是 $1/(nh) \Sigma K((x-X\_i)/h)$，**只要 `K` 积分为 1，分母就只能是 `nh`**；写成 `2nh` 是因为均匀核只取了半高（ $K=1/2$）。

### 3.3 边界效应

支撑为 $\lbrack 0,\infty)$（如指数分布）时， $x=0$ 附近的窗口/核有一半落在负半轴（数据不可能出现）；分子只数到一半的点，分母不变，于是 ${\hat{f}}(0)$ 系统性偏低，整条曲线在支撑上的积分小于 1。例：`Exp(2)` 的 $n=200, h=0.25$ 邻域法 ${\hat{f}}(0)$ 约 0.88，而真值 $f(0)=2$。这是方法性质，不是代码错；可在答案里主动说明（反射修正/边界核可改进）。

### 3.4 和直方图的关系

`histogram(X, 'BinWidth', 2*h, 'Normalization','pdf')` 就是宽度 `2h` 的直方图；在每条柱子中心高度等于均匀核邻域估计。要比较核密度和直方图，直方图一定要加 `'Normalization','pdf'`，否则纵轴是频数不是密度。

---

## 4. 区间、检验、Bootstrap 与次序统计量

### 4.1 区间覆盖率模拟（通用模板）

```matlab
cover = 0;
for r = 1:R
    % ... 生成一组样本、算区间 [L, U] ...
    cover = cover + (L <= theta0 && theta0 <= U);
end
fprintf('覆盖率=%.4f（名义 %.2f）\n', cover/R, 1-alpha);
```

- 置信区间是“重复抽样时区间覆盖固定参数 θ 的频率”，不是“θ 落在区间里的概率”（θ 是常数）。
- 覆盖率随 R 有抽样误差；写结论时把 R 和名义值一起写。

### 4.2 Bootstrap 置信区间与检验

思路：用经验分布 ${\hat{F}}\_n$ 代替未知 F，从原始样本有放回抽 n 个，算统计量 `T*`；重复 R 次得到 `T*` 分布；取分位数。

```matlab
rng(33);
n = 50;  R = 2000;
X = -log(rand(1, n))/2;              % 一组 Exp(2) 样本（真值 λ=2）
lamhat = 1/mean(X);                  % λ̂=1/X̄

% 向量化重抽样：n×R 的下标矩阵，每列一组重抽样
idx = floor(n*rand(n, R)) + 1;
Xb = X(idx);                         % n×R
Tb = 1 ./ mean(Xb, 1);               % 每列的 λ̂*

Ts = sort(Tb);
CI = [Ts(max(1,round(.025*R))), Ts(min(R,round(.975*R)))];
fprintf('λ̂=%.3f  95%% CI=[%.3f, %.3f]\n', lamhat, CI);

% Bootstrap 检验 H0: λ=1.5（双侧）：p = P*(|T*−T̂| ≥ |T̂−λ0|)
pval = mean(abs(Tb - lamhat) >= abs(lamhat - 1.5));
fprintf('p=%.3f\n', pval);
```

本机实跑（seed=33）： ${\hat{\lambda}}=1.873$， $CI=\lbrack 1.515, 2.405\rbrack$， $p=0.099$；1.5 落在区间内 ⇔ $p>0.05$ ⇔ 不拒绝 $H\_{0}: \lambda=1.5$，三者一致（置信区间与双边检验对偶）。

- 每次重抽样样本量必须仍为 n；`floor(n*rand)+1` 保证 1..n 等概率、有放回。
- R 取 1000～2000 足够；太小分位数不稳。写循环版时用 $Xb = X(floor(n\ast rand(1,n))+1); Tb(r)=...;$。
- 有统计工具箱可用 `bootstrp(R, @(XX) 1/mean(XX), X)`，但百分位区间还是手写 `sort` 清楚。

### 4.3 检验水平与功效的模拟

```matlab
rng(2026);
n = 25;  R = 4000;
mu1 = 0.5;                                     % 真实均值（备择）
X = mu1 + randn(R, n);
Z = mean(X, 2) / (1/sqrt(n));                  % H0: mu=0, sigma=1 已知时
power = mean(abs(Z) > 1.96);
fprintf('功效≈%.4f\n', power);
```

- 把 $mu1=0$ 代入，拒绝率就是第一类错误率，应接近 α=0.05； $mu1=0.5$ 时本机实跑 $power=0.7053$。
- 功效 $=1-\beta= P\_{H\_{1}}(\text{拒绝} H\_{0})$；n 越大、真实参数离 `H0` 越远，功效越高。

### 4.4 次序统计量

把样本排序 $X\_{1}\le\ldots\le X\_{n}$。分布与密度：

$$\begin{gathered}
F_{k}(x) = P(X_{k} \le x) = \Sigma_{j=k}^n C(n,j) F(x)^j \lbrack 1-F(x)\rbrack ^{n-j} \\
f_{k}(x) = n!/\lbrack (k-1)!(n-k)!\rbrack  f(x) F(x)^{k-1} \lbrack 1-F(x)\rbrack ^{n-k}
\end{gathered}$$


必须记住的三个特例：

- `U(0,1)`： $X\_{k} \sim \quad Beta(k, n-k+1)$， $E\lbrack X\_{k}\rbrack =k/(n+1)$；
- $U(0,\theta)$： $M=X\_{n}$， $P(M\le t)=(t/\theta)^n$， $E\lbrack M\rbrack =n\theta/(n+1)$；MLE 是 M 但有偏，无偏估计是 $(n+1)/n\cdot M$；精确置信区间 $\lbrack M, M/\alpha^{1/n}\rbrack$；
- $Exp(\lambda)$： $X\_{1} \sim \quad Exp(n\lambda)$， $E\lbrack X\_{1}\rbrack =1/(n\lambda)$。

```matlab
rng(4);
n = 20;  k = 5;  R = 5000;
V = zeros(R, 1);
for r = 1:R
    tmp = sort(rand(1, n));          % 一组 U(0,1)，排序
    V(r) = tmp(k);                    % 第 k 个次序统计量
end
fprintf('E[X_(5)]≈%.4f（理论 %.4f）\n', mean(V), k/(n+1));
histogram(V, 40, 'Normalization', 'pdf');
```

本机实跑（seed=4）： $mean(V)=0.2365$，理论 $5/21=0.2381$，符合。

---

## 5. 期中资料 vs 期末：留什么、不背什么

| 期中资料里的说法/做法 | 怎么处理 |
|---|---|
| 卷首写语言、4 道固定大题（模拟→MLE/矩估计→密度估计→检验） | 期中考试形式，不用背题型；把“流水线、模板”迁移到期末各章 |
| 只用 `rand`，禁用 `randn`、`poissrnd` 等 | 期中限制；原理版掌握（逆变换、Box–Muller、接受拒绝），期末若允许内置就优先内置 |
| 只考 `plot`/`histogram`，不考 t、χ²、F、Gamma | 期中口径；期末按课程题纲正常复习，MATLAB 里该用 `tinv`/`chi2inv` 等就用 |
| 接受拒绝法、KDE 邻域频率、Bootstrap、次序统计量 | 通用统计模拟能力，保留并升级到 §2–§4 |
| “考场上不跑代码” | 不等于期末/作业不用跑；代码自己跑出图与表，答案要写 n、R、seed 和理论对照 |
| 密度估计“分母 2nh” | 只对均匀核/邻域法；高斯核是 `nh`，统一按 $1/(nh)\Sigma K$ 记（§3.2） |

**一句话**：期中资料是很好的“MATLAB 入门训练”，但期末复习以 `数理统计期末复习提纲.md` 为主线；这块只负责“会用 MATLAB 模拟 + 会拿理论核对”。

---

## 6. MATLAB 语法、函数与踩坑清单

### 6.1 函数可用性（以 `which`、本机版本为准）

| 用途 | 基础 MATLAB 可用 | 统计工具箱（可能需要） | 没有时替代 |
|---|---|---|---|
| 抽样 | `rand`、`randn`、`randi`、`rng` | `poissrnd`、`exprnd`、`binornd`、`betarnd`、`normrnd` | 逆变换、Box–Muller、拒绝法（§1） |
| 分布函数/密度 | `erf`、`beta`、`gamma`、`betainc`、`betaincinv` | `normpdf`、`normcdf`、`betapdf` | 手写 `npdf`、 $0.5\ast (1+erf(z/\sqrt{2}))$ |
| 分位数 | `sort` + 下标；新版 `quantile` 可能内置 | `prctile`、`tinv`、`chi2inv` | §0 的 `qbase`、正态近似 |
| 密度估计 | 手写 $kde\_{\mathrm{normal}}$、`histogram` | `ksdensity` | §3 的 $kde\_{\mathrm{normal}}$ |
| 优化/数值解 | `fminsearch` | `mle`、`fitlm` | 自己写负对数似然 `fminsearch` |
| Bootstrap | 手写下标重抽样 | `bootstrp` | §4.2 的向量化写法 |

### 6.2 高频踩坑（写错就白丢分）

| # | 错误写法 | 正确做法 / 原因 |
|---|---|---|
| 1 | $sum(rand(n,m)<p)$ | 少了维度，整个矩阵求和成一个数；应为 $sum(rand(n,m)<p, 2)$ |
| 2 | `ceil(n*rand)` 当下标 | `rand` 可为 0 ⇒ 下标 0；用 `floor(n*rand)+1` |
| 3 | 正态方差 MLE 写 `var(X)` | `var` 分母 n−1；MLE 是 $mean((X-mean(X)).^2)$，分母 n |
| 4 | 密度估计统一写 `/ (2*n*h)` | 均匀核邻域法才是 2nh；高斯核是 `n*h`（§3.2） |
| 5 | 接受拒绝写 $\text{for} i=1:n$ | 被拒的候选不产生样本，样本会不足；用 $\text{while} k<n$ 预分配 |
| 6 | 画核估计不排序 | `plot` 按数组顺序连线会乱穿；用 `sort` 或递增网格 `xs` |
| 7 | $rand(1,n)^2$、`t-X` 维度 | 逐元素要写 $rand(1,n).^2$ 这样的点运算；隐式扩展 R2016b+ 才支持，老版本用 `bsxfun` |
| 8 | `exprnd(lam)` 当速率 | MATLAB 的 `exprnd(mu)` 参数是均值 $mu=1/\lambda$ |
| 9 | 变量名写成 ${\hat{\lambda}}$ 等带帽/希腊符号 | MATLAB 变量名用 ASCII：`lamhat`、`bhat`、`theta0`；数学符号留给公式和注释 |
| 10 | 结论写“接受 H0” | 只能写“不拒绝 H0”；不拒绝 ≠ H0 为真 |
| 11 | 把覆盖率说成“θ 落在区间的概率” | θ 固定，概率描述的是区间构造方法的长期覆盖率 |
| 12 | 循环里不 `rng` 或重复 `rng(seed)` | 脚本开头固定一次种子；循环里再固定会产生重复样本 |

### 6.3 加快速度与写报告

- 能把 R 组样本拼成 $R\times n$ 矩阵的，就一次性生成、按行算（`mean(X,2)`、`sum(...,2)`）；比 $\text{for} r=1:R$ 快很多。
- 大模拟分组做： $R=2e4$、 $n=1000$ 的 double 矩阵约 160 MB，够用但要留内存；Bootstrap 的 $n\times R$ 矩阵较小。
- 写报告/答题的建议结构：
  1. **模型与参数**：真值 `theta0`、样本量 `n`、重复次数 `R`、种子；
  2. **公式**：统计量/核函数/区间公式；
  3. **代码或关键代码行**（老师要求时）；
  4. **图**：直方图 + 理论曲线、图例、坐标轴；
  5. **数值表**：经验值与理论值并列（均值、方差、偏差、MSE、覆盖率）；
  6. **结论**：无偏性/相合性/渐近正态/覆盖率/带宽权衡，一句话说清。

---

## 7. 速查与动手自测

### 7.1 一页速查

| 任务 | 核心代码 | 理论对照 |
|---|---|---|
| $Exp(\lambda)$ 样本 | `-log(rand(1,n))/lambda` | 均值 $1/\lambda$，方差 $1/\lambda^{2}$ |
| `N(0,1)` 样本 | `sqrt(-2*log(U)).*cos(2*pi*V)`， $U,V=rand(1,n)$ | 均值 0，方差 1 |
| 伯努利 / 二项 | $double(rand(1,n)<p)$ / $sum(rand(n,m)<p,2)$ | `p`； $mp, mp(1-p)$ |
| 泊松逆变换 | 累积到 $F\ge u$ 的 `k` | 均值=方差= $\lambda$ |
| 均匀核邻域法 | $sum(abs(X-x)<=h)/(2\ast n\ast h)$ | 高斯核用 $mean(\exp(-0.5\ast ((x-X)/h).^2))/... /(sqrt(2\ast pi)\ast h)$ |
| 泊松 MLE 分布 | $lamhat=mean(X,2)$ | $E=\lambda$， $\mathrm{Var}=\lambda/n$， $n{\hat{\lambda}}\sim Poisson(n\lambda)$ |
| Logistic MLE | Newton： $t=t-Z./H$ | ${\hat{\theta}}\approx N(\theta,3/n)$ |
| Beta(A,B) 抽样 | $u=sort(rand(A+B-1,M),1); u(A,:)$ | 均值 `A/(A+B)`，方差 $AB/\lbrack (A+B)^{2}(A+B+1)\rbrack$ |
| Bootstrap | $idx=floor(n\ast rand(n,R))+1$ | 取 T\* 分位数/比较偏差 |
| 次序统计量 | `sort(X)` | `U(0,1)` 的 $X\_{k}\sim Beta(k,n-k+1)$ |

### 7.2 上手自测（先遮住答案）

1. **接受拒绝**：用 `rand` 生成密度 $f(x)=6x(1-x)$（0<x<1）的 10000 个样本，求 M、接受率并验证均值方差。
2. **KDE**：生成 Exp(2) 的 200 个样本，用高斯核、h=0.12/0.30/0.80 画 ${\hat{f}}\_h$ 与真密度；解释 x=0 处为何偏低。
3. **泊松 MLE**：λ=4、n=25、R=20000 模拟 λ̂ 的分布，写出理论均值/方差；估计 95% Wald 区间的实际覆盖率。
4. **Logistic**：θ=2、n=500、R=2000，用 Newton 求 θ̂；它的渐近分布是什么？CRLB 是多少？
5. **Beta 后验**：Beta(1,1) 先验、n=10、s=7，后验是什么？用整数次序统计量技巧抽 10^5 个并估计 95% 等尾区间。
6. **回归**：β=2、σ=1.5、n=60、x=linspace(0,5,n)'，求 Sxx、Var(β̂)；模拟 β̂ 与 95% 区间覆盖率。
7. **Bootstrap**：Exp(2)、n=50 的一组样本，写出有放回重抽样代码、95% 百分位区间，并说明如何与 H0:λ=1.5 的检验对照。
8. **次序统计量**：U(0,θ)、n=20，写出 M=X\_(20) 的分布、E(M)、MVUE，以及 θ 的精确 95% 置信区间。

**答案要点**：

1. $M=f(0.5)=1.5$，接受率 $1/M=2/3$；循环 $\text{while} k<n$，判据 $rand < 4\ast Y\ast (1-Y)$；理论均值 0.5、方差 0.05；本机实跑 0.4969、0.0495。
2. h=0.30 接近最优（ $h\_{\mathrm{opt}}(0)\approx0.323$），h=0.12 锯齿、h=0.80 过平滑；边界窗口一半在负半轴，分子少、分母不变 ⇒ 低估。
3. $E\lbrack {\hat{\lambda}}\rbrack =4$、 $\mathrm{Var}=4/25=0.16$、 $sd=0.4$；精确 $n{\hat{\lambda}}\sim Poisson(100)$；Wald 覆盖率本机 0.9432（有限样本略低于 0.95）。
4. ${\hat{\theta}}\approx N(2, 3/500)$，即 $z=({\hat{\theta}}-2)/\sqrt{3/500}$ 标准化； $I=1/3$， $CRLB=3/n=0.006$；Newton 用 $p=1/(1+\exp(t-X))$、 $Z=\Sigma(2p-1)$、 $H=-2\Sigma p(1-p)$。
5. 后验 `Beta(8,4)`；均值 $8/12=0.6667$，方差 $32/(12^{2}\cdot13)=0.01709$，95% 等尾区间约 `[0.390,0.891]`；抽样 $u=sort(rand(11,M),1); post=u(8,:)$。
6. $Sxx\approx129.2373$， $\mathrm{Var}({\hat{\beta}})=2.25/129.2373\approx0.01741$；模拟均值 2、方差约 0.017；覆盖率约 0.95（严格用 $tinv(0.975,58)=2.0017$）。
7. $idx=floor(n\ast rand(n,R))+1; Tb=1./mean(X(idx),1)$；CI 取 `Tb` 的 2.5%/97.5% 分位； $p=mean(abs(Tb-{\hat{\lambda}})\ge abs({\hat{\lambda}}-1.5))$，1.5 在 CI 内 ⇔ p>0.05。
8. $P(M\le t)=(t/\theta)^{20}$， $f\_M(t)=20t^{19}/\theta^{20}$； $E(M)=20/21\theta$，MVUE `21M/20`；精确 95% CI $\lbrack M, M/0.05^{1/20}\rbrack \approx\lbrack M, 1.1616M\rbrack$。

### 7.3 本文件核心代码的 MATLAB 实跑记录

环境：MATLAB R2026a（`-batch` 批处理），各例种子已在代码中固定；数值随种子/版本略有浮动。

| 例子 | 实跑输出（摘要） | 理论/判断 |
|---|---|---|
| 随机数基础（Exp(2)/N(0,1)/Ber(.3)/B(10,.3)） | 均值 0.4968 / −0.0030 / 0.3006 / 3.0049；方差 0.2468 / 0.9940 / 0.2102 / 2.0655 | 0.5,0.25；0,1；0.3,0.21；3,2.1 |
| 接受拒绝 $6x(1-x)$ | 均值 0.4969，方差 0.0495 | 0.5，0.05 |
| 泊松 MLE（λ=4,n=25,R=20000） | mean 4.0014，var 0.1617，Wald 覆盖率 0.9432 | 4，0.16 |
| Logistic（θ=2,n=500,R=2000） | mean 2.0006，var 0.00573，max score 5e-14 | 2，0.006 |
| 回归（β=2,n=60,R=4000） | mean 2.0005，var 0.0168，cover 0.9527 | 2，0.01741 |
| Beta(8,4) 次序统计量抽样 | mean 0.6666，var 0.01702，CI [0.3897,0.8897] | 0.6667，0.01709，[0.3903,0.8907] |
| Bootstrap（Exp(2),n=50,R=2000） | λ̂=1.873，CI [1.515,2.405]，p=0.099 | 1.5 在区间内且 p>0.05 |
| 次序统计量（n=20,k=5,R=5000） | mean 0.2365 | 5/21=0.2381 |
| 功效（μ1=0.5,n=25,R=4000） | 0.7053 | 正态近似约 0.70 |

> 说明：模拟是“验证/探索”工具，不是证明；考试写结论时要先给解析结果，再用模拟数值对照。代码是否要求提交以老师/作业说明为准。
