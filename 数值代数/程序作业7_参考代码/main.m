clear; clc; format long g;
%% 上机题 1：n=50，对角 4、次对角 1；只输出特征值
n1 = 50;
a1 = 4*ones(n1,1); b1 = ones(n1-1,1);
A1 = diag(a1) + diag(b1,1) + diag(b1,-1);
[lam1, ~, sw] = jacobi_cyclic(A1, 1e-13, 100);
lam1 = sort(lam1);
exact1 = 4 + 2*cos((1:n1)'*pi/(n1+1));
exact1 = sort(exact1);
disp('=== 上机题 1：Jacobi 方法，n = 50 ===')
disp(['扫描次数：', num2str(sw)])
disp(['最大绝对误差：', num2str(max(abs(lam1-exact1)), '%0.3e')])
disp('全部特征值（从小到大）：')
disp(lam1)
%% 上机题 2：n=100，对角 2、次对角 -1；求最大最小特征值及特征向量
n2 = 100;
a2 = 2*ones(n2,1); b2 = -ones(n2-1,1);
A2 = diag(a2) + diag(b2,1) + diag(b2,-1);
lam_min = bisect_eig(a2, b2, 1, 1e-13, 200);
lam_max = bisect_eig(a2, b2, n2, 1e-13, 200);
v0 = ones(n2,1);
[vmin, hmin] = inv_iter_tridiag(a2, b2, lam_min, v0, 1e-12, 100);
[vmax, hmax] = inv_iter_tridiag(a2, b2, lam_max, v0, 1e-12, 100);
emin = 2 - 2*cos(pi/(n2+1));
emax = 2 + 2*cos(pi/(n2+1));
disp('=== 上机题 2：二分法 + 反幂法，n = 100 ===')
disp(['lambda_min = ', num2str(lam_min, '%.12f'), '，精确值 ', num2str(emin, '%.12f')])
disp(['lambda_max = ', num2str(lam_max, '%.12f'), '，精确值 ', num2str(emax, '%.12f')])
disp(['||A vmin - lam_min vmin|| = ', num2str(norm(A2*vmin - lam_min*vmin), '%.3e')])
disp(['||A vmax - lam_max vmax|| = ', num2str(norm(A2*vmax - lam_max*vmax), '%.3e')])
disp(['反幂迭代次数：vmin ', num2str(length(hmin)), '，vmax ', num2str(length(hmax))])
disp('vmin 的前 5 个分量：'); disp(vmin(1:5).')
disp('vmax 的前 5 个分量：'); disp(vmax(1:5).')
