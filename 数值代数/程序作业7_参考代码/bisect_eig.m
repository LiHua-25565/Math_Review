function lam = bisect_eig(a, b, m, tol, maxit)
% 二分法求对称三对角阵 T 的第 m 个（从小到大）特征值
if nargin < 4, tol = 1e-12; end
if nargin < 5, maxit = 100; end
a = a(:); b = b(:); n = length(a);
rowsum = abs(a) + [0; abs(b)] + [abs(b); 0];
R = max(rowsum);           % ||T||_inf
L = -R; U = R;
for it = 1:maxit
    mid = (L + U)/2;
    if (U - L) <= tol*max(1, abs(mid)), break; end
    if sturm_count(a, b, mid) >= m
        U = mid;
    else
        L = mid;
    end
end
lam = (L + U)/2;
end
