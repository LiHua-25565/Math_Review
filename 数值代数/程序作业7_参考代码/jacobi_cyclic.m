function [lam, V, sweep] = jacobi_cyclic(A, tol, max_sweep)
% 循环（过关）Jacobi 方法：求实对称矩阵全部特征值与特征向量
% A: 实对称矩阵；lam: 特征值（列向量）；V: 特征向量矩阵（列）
if nargin < 2, tol = 1e-12; end
if nargin < 3, max_sweep = 100; end
A = (A + A')/2;
n = size(A,1);
V = eye(n);
for sweep = 1:max_sweep
    off = max(max(abs(A - diag(diag(A)))));
    scale = max(1, max(abs(diag(A))));
    if off <= tol*scale, break; end
    sweep_done = sweep;
    for p = 1:n-1
        for q = p+1:n
            apq = A(p,q);
            if abs(apq) <= 1e-18*scale, continue; end
            tau = (A(q,q) - A(p,p)) / (2*apq);
            if tau == 0
                t = 1;                  % theta = pi/4
            else
                t = sign(tau) / (abs(tau) + sqrt(1 + tau^2));
            end
            c = 1/sqrt(1 + t^2);
            s = t*c;
            for k = 1:n
                if k ~= p && k ~= q
                    akp = A(k,p); akq = A(k,q);
                    A(k,p) = c*akp - s*akq;
                    A(k,q) = s*akp + c*akq;
                    A(p,k) = A(k,p);
                    A(q,k) = A(k,q);
                end
            end
            app = A(p,p); aqq = A(q,q); apq0 = A(p,q);
            A(p,p) = c^2*app - 2*s*c*apq0 + s^2*aqq;
            A(q,q) = s^2*app + 2*s*c*apq0 + c^2*aqq;
            A(p,q) = 0; A(q,p) = 0;
            vp = V(:,p); vq = V(:,q);
            V(:,p) = c*vp - s*vq;
            V(:,q) = s*vp + c*vq;
        end
    end
end
lam = diag(A);
if ~exist('sweep_done','var'), sweep_done = 0; end
sweep = sweep_done;
end
