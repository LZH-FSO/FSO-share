function L = genlaguerre(p, alpha, x)
% 计算广义拉盖尔多项式 L_p^alpha(x)
% 输入:
%   p     - 径向阶数（非负整数）
%   alpha - 广义参数（>= 0）
%   x     - 自变量（可以是矩阵）
%
% 输出:
%   L     - 对应阶数和参数下的多项式值

    if p == 0
        L = ones(size(x));
    elseif p == 1
        L = 1 + alpha - x;
    else
        L0 = ones(size(x));
        L1 = 1 + alpha - x;
        for n = 2:p
            L = ((2*n - 1 + alpha - x).*L1 - (n - 1 + alpha)*L0)/n;
            L0 = L1;
            L1 = L;
        end
    end
end
