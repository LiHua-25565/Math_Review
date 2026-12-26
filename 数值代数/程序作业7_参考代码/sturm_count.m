function cnt = sturm_count(a, b, x)
% 计算对称三对角阵 T 在 (-inf, x) 内的特征值个数
% a: 对角线 n×1；b: 次对角线 (n-1)×1
a = a(:); b = b(:); n = length(a);
q = a(1) - x;
cnt = 0;
if q < 0, cnt = cnt + 1; end
for k = 2:n
    if q == 0
        q = abs(b(k-1))*eps;   % 按约定把 0 替换为很小的正数
    end
    q = a(k) - x - b(k-1)^2/q;
    if q < 0, cnt = cnt + 1; end
end
end
