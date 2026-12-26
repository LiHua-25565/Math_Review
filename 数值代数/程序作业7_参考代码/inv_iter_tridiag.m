function [v, hist] = inv_iter_tridiag(a, b, mu, v, tol, maxit)
% 带位移反幂法求 (T - mu I)^{-1} 的主特征向量（对应 mu 最近的特征值）
if nargin < 5, tol = 1e-12; end
if nargin < 6, maxit = 100; end
a = a(:); b = b(:); v = v(:); v = v/norm(v);
hist = zeros(maxit,1);
for k = 1:maxit
    w = tridiag_solve(a, b, v, mu);
    w = w/norm(w);
    if dot(w,v) < 0, w = -w; end
    hist(k) = norm(w - v);
    v = w;
    if hist(k) < tol
        hist = hist(1:k);
        break;
    end
end
end
