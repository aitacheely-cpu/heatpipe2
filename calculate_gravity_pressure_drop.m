function deltaP_gravity = calculate_gravity_pressure_drop(L, xin, xout, rho_g, rho_l, g)
% 计算竖直管内工质的重力压降
% 输入参数:
%   L - 管长 [m]
%   xin - 进口干度
%   xout - 出口干度
%   rho_g - 气相密度 [kg/m³]
%   rho_l - 液相密度 [kg/m³]
%   g - 重力加速度 [m/s²]，默认为9.81
% 输出参数:
%   deltaP_gravity - 重力压降 [Pa]

    % 设置默认重力加速度
    if nargin < 6
        g = 9.81;  % 默认地球重力加速度
    end

    % 检查积分参数
    if isnan(L) || isinf(L) || L < 0
        error('积分长度 L 无效: %.6f', L);
    end
    
    if L <= 0
        deltaP_gravity = 0;
        return;
    end

    % 定义沿管长的干度变化函数（线性变化）
    function x = dryness_fraction(z)
        x = xin + (xout - xin) * z / L;
    end

    % 定义空隙率alpha的计算函数 - 向量化版本
    function alpha_val = alpha_function(z)
        x_val = dryness_fraction(z);
        % 初始化alpha_val为与x_val相同大小的数组
        alpha_val = zeros(size(x_val));
        
        % 避免除零错误，当x接近0时进行处理
        idx0 = (abs(x_val) < 1e-10);
        idx1 = (abs(1 - x_val) < 1e-10);
        idx_normal = ~(idx0 | idx1);
        
        % 处理不同情况
        alpha_val(idx0) = 0;
        alpha_val(idx1) = 1;
        alpha_val(idx_normal) = 1 ./ (1 + (1 - x_val(idx_normal)) ./ x_val(idx_normal) * rho_g / rho_l);
    end

    % 定义混合密度函数
    function rho_m_val = mixture_density(z)
        alpha_val = alpha_function(z);
        rho_m_val = rho_g * alpha_val + rho_l * (1 - alpha_val);
    end

    % 计算重力压降：对ρ_m*g沿管长进行积分
    % ΔP_gravity = ∫₀ᴸ ρ_m(z) * g * dz
    pressure_drop_integrand = @(z) mixture_density(z) * g;
    deltaP_gravity = integral(pressure_drop_integrand, 0, L, 'ArrayValued', false);
end