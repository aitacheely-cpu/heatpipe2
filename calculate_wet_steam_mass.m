function total_mass = calculate_wet_steam_mass(L, A, xin, xout, rho_g, rho_l)
% 计算管内工质的总质量
% 输入参数:
%   L - 管长 [m]
%   A - 横截面积 [m²]
%   xin - 进口干度
%   xout - 出口干度
%   rho_g - 气相密度 [kg/m³]
%   rho_l - 液相密度 [kg/m³]
% 输出参数:
%   total_mass - 管内工质总质量 [kg]

    % 检查积分参数
    if isnan(L) || isinf(L) || L < 0
        error('积分长度 L 无效: %.6f', L);
    end
    
    if L <= 0
        total_mass = 0;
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

    % 计算总质量：对密度沿管长进行积分，然后乘以横截面积
    mass_per_length = @(z) mixture_density(z) * A;
    total_mass = integral(mass_per_length, 0, L, 'ArrayValued', false);
end