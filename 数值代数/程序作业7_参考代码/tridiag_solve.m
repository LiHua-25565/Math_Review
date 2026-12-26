function w = tridiag_solve(a, b, rhs, mu)
% 解 (T - mu*I) w = rhs，T 为对称三对角阵（Thomas 算法）
a = a(:); b = b(:); rhs = rhs(:); n = length(a);
d = a - mu;
cp = zeros(n,1); dp = zeros(n,1);
cp(1) = b(1)/d(1);
dp(1) = rhs(1)/d(1);
for i = 2:n-1
    den = d(i) - b(i-1)*cp(i-1);
    cp(i) = b(i)/den;
    dp(i) = (rhs(i) - b(i-1)*dp(i-1))/den;
end
if n >= 2
    den = d(n) - b(n-1)*cp(n-1);
    dp(n) = (rhs(n) - b(n-1)*dp(n-1))/den;
end
w = zeros(n,1); w(n) = dp(n);
for i = n-1:-1:1
    w(i) = dp(i) - cp(i)*w(i+1);
end
end
