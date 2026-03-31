clc;
clear;
omega = 0; % 倾角
D_vessel = 1.8; % 压力容器直径
D_rise = 0.05; % 上升管内径
D_down = 0.05; % 下降管内径
L_vessel = 2.125; % 压力容器长度
L_rise = 1.2; % 上升管长度
L_down = L_rise + D_vessel; % 下降管长度
L_cond = 4; % 冷凝段长度
D_cond = 0.02; % 冷凝段内径
number_tube = 1; % 并联支管数量
number_tube_e = 8;
number_tube_c = 10;
S_cond = 0.04; % 冷凝段支管间距
T_air = 323; % 环境温度
T_e_w = 523; % 蒸发段壁温
filling_rate =22; % 目标充液率(%)
S_fin = 0.01; % 翅片间距
D_fin = 0.125; % 翅片直径
Dcon = 0.02; % 蒸发段内径
tcon = 0.0025; % 蒸发段壁厚
L_evapor = pi * D_vessel / 2; % 蒸发段的长度（是弯曲的）
D = Dcon + 2 * tcon; % 蒸发段和冷凝段管的外径
Rcon = log(D / (D - 2 * tcon)) / 2 / pi / 22; % 管壁热阻，其中22是管壁材料的导热系数
tol_dp = 50; % 压降收敛判据（Pa）
tol_m_all = 1e-6; % m_all 二分括区间宽度收敛判据（kg/s），用于避免数值噪声/不连续导致的死循环
max_iter_m_all = 500; % m_all 最大迭代次数
% 自适应步长参数初始化

step_T_subcooling = 1;
step_m_all = 0.02;
step_H_down = 0.05;
prev_error_T_sat = inf;
prev_error_T_subcooling = inf;
prev_error_m_all = inf;
prev_error_H_down = inf;
osc_T_sat = 0;
osc_T_subcooling = 0;
osc_m_all = 0;
counter_T_sat = 0;

% =================== 收敛监视器：H_down & m_all & T_sat ===================
enable_monitor = true; % true: 开启迭代收敛曲线实时监视
monitor_update_every = 200; % 保留变量，但不再用于刷新频率（改为每次迭代都刷新）
save_history_to_csv = strcmpi(getenv('SHP_SAVE_CSV'),'1'); % 设环境变量 SHP_SAVE_CSV=1 则保存CSV

% 迭代历史（动态追加）
hist_H_down = []; hist_err_H_down = []; hist_fill = [];
hist_m_all = []; hist_err_m_all = []; hist_dp = []; hist_T_sat_for_m = []; hist_T_subcool_for_m = [];
hist_T_sat = []; hist_err_T_sat = []; hist_Q_e = []; hist_Q_c = [];
hist_p_in_e = []; hist_p_one_e_water = []; hist_p_two_e = []; hist_p_one_e_steam = []; hist_p_g_one_e = []; hist_p_g_two_e = []; hist_p_out_e = [];
hist_p_rise_f = []; hist_p_rise_g = [];
hist_p_one_c_steam = []; hist_p_two_c = []; hist_p_one_c = []; hist_p_out_c = []; hist_p_in_c = [];
hist_p_down_f = []; hist_p_down_g = [];
hist_volume_e_1 = []; hist_volume_r_1 = []; hist_volume_c_1 = []; hist_volume_d_1 = [];
hist_x = [];
hist_x1 = []; hist_rho_m = []; hist_rho_m1 = []; hist_L_superheat_c = []; hist_L_subcool_c = []; hist_L_twophase_c = []; hist_m_c_two = [];

% 新增热量分量历史
hist_Q_e_two = [];
hist_Q_e_one_steam = [];
hist_Q_c_two = [];
hist_Q_one_c_steam = [];
hist_Q_one_c_water = [];

if enable_monitor
    % 初始化所有监视器（将在T_sat循环内确保有效）
    mon = []; mon_tsat = []; mon_comp = []; mon_vol = []; mon_x = []; mon_extra = [];
    mon_heat = []; % 新增热量监视器
end

q_formula=160000;
while 1
T_sat =T_e_w-15; % 初始饱和温度猜测，你也可以改成 402 再试
step_T_sat = 2;
while 1
    T_subcooling = T_sat; % 初始假设无过冷度 (过冷度为0)
    counter_T_sub = 0;    % 新增：过冷度循环计数器
    
    while 1 % ====================== 新增：过冷度循环 ======================
        counter_m_all = 0;
        m_all = 0.3; % 初始设定的流量
        best_abs_dp = inf; m_best = m_all; dp_best = NaN;
        % 重置m_all循环的自适应参数
    step_m_all_inner = step_m_all;
    prev_error_m_all_inner = inf;
    osc_m_all_inner = 0;
    % --- m_all 求解状态：括区间 + 二分（稳定收敛） ---
    have_bracket = false;
    m_prev = NaN;  dp_prev = NaN;
    m_lo  = NaN;  dp_lo  = NaN;
    m_hi  = NaN;  dp_hi  = NaN;
    % 预搜索步长（用于尚未括到区间时）
    step_m_all_min = 1e-4;
    step_m_all_max = step_m_all; % 最大不超过初始步长
    while 1
        H_down = 0.3; % 初始下降段充液比例
        counter_H_down = 0;
        % 重置H_down循环的自适应参数
        step_H_down_inner = step_H_down;
        prev_error_H_down_inner = inf;
        osc_H_down_inner = 0;
        while 1
            % ====================== 蒸发段计算 ======================
            m_i = m_all / number_tube_e;
            % 参数设置
            m_tot = m_all; % 总质量流量，来自前面的计算
            P_sat = IAPWS_IF97('psat_T', T_sat);
            den_water = 1 / IAPWS_IF97('vL_p', P_sat);
            den_steam = 1 / IAPWS_IF97('vV_p', P_sat);
            hLsat = IAPWS_IF97('hL_p', P_sat);
            hVsat = IAPWS_IF97('hV_p', P_sat);
            mu_water = IAPWS_IF97('mu_ph', P_sat, hLsat);
            mu_steam = IAPWS_IF97('mu_ph', P_sat, hVsat);
            P_sat_subcooling = IAPWS_IF97('psat_T', T_subcooling);
            den_water_subcooling = 1 / IAPWS_IF97('vL_p', P_sat_subcooling);
            hLsat_subcooling = IAPWS_IF97('hL_p', P_sat_subcooling);
            mu_water_subcooling = IAPWS_IF97('mu_ph', P_sat_subcooling, hLsat_subcooling);
            volume_v_sat = IAPWS_IF97('vV_p', P_sat);
            volume_water_sat = IAPWS_IF97('vL_p', P_sat);
            % ========== 蒸发段压降 ==========
            % 1. 过冷区长度计算
            P_average = IAPWS_IF97('psat_T', (T_subcooling + T_sat) / 2);
            h_average = IAPWS_IF97('hL_p', P_average);
            cp_average = IAPWS_IF97('cp_ph', P_average, h_average);
            v_e_one_water = m_i / ((den_water_subcooling + den_water) / 2) / (pi * Dcon^2 / 4);
            Re_e_one_water = ((den_water_subcooling + den_water) / 2) * v_e_one_water * Dcon / mu_water_subcooling;
            P_e_w = IAPWS_IF97('psat_T', T_e_w);
            h_e_w = IAPWS_IF97('hL_p', P_e_w);
            mu_e_w = IAPWS_IF97('mu_ph', P_e_w, h_e_w);
            Pr = 1.08;
            if Re_e_one_water <= 1000
                Nu_e_one_water = 1.86 * (Re_e_one_water * Pr * 0.02/0.3)^0.3333 * (mu_water / mu_e_w)^0.14;
            else
                kesai = (1.82 * log(Re_e_one_water) - 1.64)^-2 / 8;
                Nu_e_one_water = kesai * (Re_e_one_water - 1000) * Pr / (1 + 12.7 * (kesai)^0.5 * (Pr^0.66667 - 1));
            end
            hLsat = IAPWS_IF97('hL_p', P_sat);
            hVsat = IAPWS_IF97('hV_p', P_sat);
            hVL = hVsat - hLsat;
            k_water = IAPWS_IF97('k_ph', P_sat, hLsat);
            h_e_one_water = Nu_e_one_water * k_water / Dcon;
            L_subcool_1 = m_i * cp_average * 1000 * (T_sat - T_subcooling) *(1/pi/Dcon/h_e_one_water+Rcon)/(T_e_w - (T_subcooling + T_sat) / 2);
            L_subcool = min(L_subcool_1, L_evapor);
            % 2. 两相区长度计算
            h_sat = IAPWS_IF97('hL_p', P_sat);
            cp_sat = IAPWS_IF97('cp_ph', P_sat, h_sat);
            Nu_e_two = 0.32 * (den_water^0.65 * k_water^0.3 * (cp_sat * 1000)^0.7 * 9.81^0.2 * q_formula ^0.4 / den_steam^0.25 / (hVL * 1000)^0.4 / mu_water^0.1) * (P_sat / 0.101)^0.3;
            h_e_two = Nu_e_two * k_water / Dcon;
            L_twophase_1 = (m_i * hVL * 1000) *(1/pi/Dcon/h_e_two+Rcon)/ (T_e_w - T_sat);
            L_twophase = min(L_evapor - L_subcool, L_twophase_1);
            % 检查关键参数是否有效
            if L_twophase < 0 || isnan(L_twophase) || isinf(L_twophase)
                fprintf('错误：L_twophase 无效，值为: %.6f\n', L_twophase);
                fprintf('当前参数状态：\n');
                fprintf(' T_sat = %.2f K\n', T_sat);
                fprintf(' T_subcooling = %.2f K\n', T_subcooling);
                fprintf(' m_all = %.6f kg/s\n', m_all);
                fprintf(' H_down = %.4f\n', H_down);
                fprintf(' L_evapor = %.4f m\n', L_evapor);
                fprintf(' L_subcool = %.4f m\n', L_subcool);
                fprintf(' L_twophase_1 = %.4f m\n', L_twophase_1);
                error('程序因 L_twophase 无效而停止');
            end
            % 3. 过热区长度计算
            L_superheat = max(L_evapor - L_subcool - L_twophase, 0);
            if L_superheat == 0
                x = L_twophase / L_twophase_1;
            elseif L_superheat > 0
                x = 1;
            else
                fprintf('计算有误...\n');
            end
            % 质量通量
            A_tube = pi * (Dcon / 2)^2;
            % —— 分项压降
            % 1) 单相（过冷段）摩擦压降
            if Re_e_one_water <= 2300
                f_one = 16 / Re_e_one_water;
            else
                f_one = 0.079 / Re_e_one_water^0.25;
            end
            G = m_i / (pi * Dcon^2 / 4);
            p_one_e_water = -2*(f_one * (L_subcool / Dcon)) * (G^2 / den_water_subcooling);
            % 2) 两相摩擦压降
            if L_twophase > 0
                mu_tp=1/(x/mu_water+(1-x)/mu_steam);
                Re_tp=G*Dcon/mu_tp;
                if Re_tp<2000
                    f_tp=16/Re_tp;
                elseif Re_tp>=2000
                    f_tp=0.079/Re_tp^0.25;
                end
                p_two_e=-2*f_tp*G^2/den_water/Dcon*(L_twophase+x/4*(den_water/den_steam-1)*L_twophase);
            else
                fprintf('警告：L_twophase = 0，跳过两相区积分计算\n');
                p_two_e = 0;
                if L_twophase == 0
                    x = 0;
                end
            end
            % 3) 单相（过热段）摩擦压降
            v_e_one_steam = m_i / den_steam / (pi * Dcon^2 / 4);
            Re_e_one_steam = den_steam * v_e_one_steam * Dcon / mu_steam;
            if Re_e_one_steam <= 2300
                f_one = 16 / Re_e_one_steam;
            else
                f_one = 0.079 / Re_e_one_steam^0.25;
            end
            G = m_i / (pi * Dcon^2 / 4);
            p_one_e_steam = -2*(f_one * (L_superheat / Dcon)) * (G^2 / den_steam);
            Pr = 1;
            Nu_e_one_steam=0.023*Re_e_one_steam^0.8*Pr^0.4;
            h_e_one_steam = Nu_e_one_steam * 0.035 / Dcon;
            Q_e_one_steam =  (T_e_w - T_sat)/(1/Dcon/pi/h_e_one_steam/L_superheat+Rcon/L_superheat);
            if x<=1
                T_e_out=T_sat;
            else
            T_e_out = T_sat + Q_e_one_steam / cp_sat / 1000;
            end
            % 4) 重力压降
            p_g_one_e = -(den_water_subcooling + den_water) / 2 * 9.81 * D_vessel * L_subcool / L_vessel * cos(omega);
            L = L_twophase / L_vessel * D_vessel;
            xin = 0;
            xout = x;
            rho_g = den_steam;
            rho_l = den_water;
            g = 9.81;
            if L <= 0
                fprintf('警告：重力压降计算中 L=%.6f，跳过计算\n', L);
                p_g_two_e = 0;
            else
                p_g_two_e = -calculate_gravity_pressure_drop(L, xin, xout, rho_g, rho_l, g) * cos(omega);
            end
            % 5) 入口/出口局部损失
            rho_in = den_water_subcooling;
            v_in = m_i / (rho_in * A_tube);
            p_in_e = -1.1 * (rho_in * v_in^2 / 2);
            MF = G^2 / den_water * (den_water / den_steam - 1) * x * (1 - x) * (1.1 / (2 + 1.5));
            if x>0&&x<1
                p_out_e = -(1.978 * G^2 / 2 / den_water * (1 + x * (den_water / den_steam) - 1) + MF);
            elseif x==1
                p_out_e=-1.978* G^2 / 2 / den_steam;
            elseif x==0
                p_out_e=-1.978* G^2 / 2 / den_water;
            end
            pressure_drop_e = p_one_e_water + p_two_e + p_one_e_steam + p_g_one_e + p_g_two_e + p_in_e + p_out_e;
            Q_e_one_water=(T_sat-T_subcooling)*m_i*cp_average*1000;
            Q_e_two=m_i*hVL*1000*x;
            Q_e = number_tube_e * ( Q_e_one_water+Q_e_two+ Q_e_one_steam);
            % ====================== 上升段压降 ======================
            if x == 1
                G = m_all / (pi * D_rise^2 / 4);
                v_rise_v = m_all / den_steam / (D_rise^2 * pi / 4);
                Re_rise_v = den_steam * v_rise_v * D_rise / mu_steam;
                f_rise = (0.0032 + 0.221 / Re_rise_v^0.237) / 4;
                p_rise_f = 4 * f_rise / D_rise * G^2 / 2 / den_steam;
            elseif (0 < x) && (x < 1)
                G = m_all / (pi * D_rise^2 / 4);
                mu_tp=1/(x/mu_water+(1-x)/mu_steam);
                Re_tp=G*D_rise/mu_tp;
                if Re_tp<2000
                    f_tp=16/Re_tp;
                elseif Re_tp>=2000
                    f_tp=0.079/Re_tp^0.25;
                end
                p_rise_f = -2*f_tp*G^2/den_water/D_rise*(L_rise+x/4*(den_water/den_steam-1)*L_rise);
            elseif x==0
                G = m_all / (pi * D_rise^2 / 4);
                v_rise_l = m_all / den_water / (D_rise^2 * pi / 4);
                Re_rise_l = den_water* v_rise_l * D_rise / mu_water;
                f_rise = (0.0032 + 0.221 / Re_rise_l^0.237) / 4;
                p_rise_f = 4 * f_rise / D_rise * G^2 / 2 / den_water;
            end
            % 重力压降
            if x == 0
                alpha = 0;
            elseif x == 1
                alpha = 1;
            else
                alpha = 1 / (1 + (1 - x) / x * den_steam / den_water);
            end
            rho_m = den_steam * alpha + den_water * (1 - alpha);
            p_rise_g = -rho_m * 9.81 * L_rise * cos(omega);
            p_rise = p_rise_f + p_rise_g;
            % ====================== 冷凝段计算 ======================
             P_c = (P_sat * 1000000 + p_rise + pressure_drop_e) / 1000000;
            T_sat_c = IAPWS_IF97('Tsat_p', P_c);
            hLsat_c = IAPWS_IF97('hL_p', P_c);
            hVsat_c = IAPWS_IF97('hV_p', P_c);
            hVL_c = hVsat_c - hLsat_c;                     % 潜热 (kJ/kg)

            if L_superheat == 0
                x_c = x - cp_sat * (T_sat - T_sat_c) / hVL_c;
            else
                x_c = 1;
            end
            m_i = m_all / number_tube_c;
            A_cond_tube = pi * (D_cond / 2)^2;
            G_cond = m_i / A_cond_tube;
            % 过热气区壁温确定 + 过热区长度计算
            if L_superheat == 0
                L_superheat_c = 0;
                Q_one_c_steam = 0;
            elseif L_superheat > 0
                T_w_one_steam = T_e_out - 0.1;
                step_T_w_one_steam = 0.1;
                prev_error_T_w_one_steam = inf;
                osc_T_w_one_steam = 0;
                counter_T_w_one_steam = 0;
                while 1
                    v_c_one_steam = m_i / den_steam / (pi * D_cond^2 / 4);
                    Re_c_one_steam = den_steam * v_c_one_steam * Dcon / mu_steam;
                    G = m_i / (pi * D_cond^2 / 4);
                    Pr = 1;
                     Nu_c_one_steam=0.023*Re_c_one_steam^0.8*Pr^0.4;
                    hin = Nu_c_one_steam * 0.035 / D_cond;
                    Ras = 9.81 * 0.00367 * (T_w_one_steam - T_air) * S_fin^4 / 0.00002 / 0.00002 / D_fin;
                    kesai2 = D_fin / D;
                    Nus = -3.827 + 0.047 * Ras^0.348 * kesai2^0.173 + 1.039 * Ras^0.175 + 2.548 * kesai2^0.009;
                    A = L_cond / (0.001 + S_fin) * 2 * pi * (D_fin^2-D^2) / 4 ;
                    Qout = Nus * A * (T_w_one_steam - T_air) * 0.03 / S_fin + 0.7 * 0.0000000567 * pi * D_fin * L_cond * (T_w_one_steam^4 - T_air^4);
                    Qin = (1 / pi/D_cond /hin/L_cond + Rcon/L_cond)^-1 * (T_sat_c - T_w_one_steam);
                    error_T_w_one_steam = (Qin - Qout) / Qin;
                    if abs(error_T_w_one_steam) <= 0.01
                        hout = Qout / A / (T_w_one_steam - T_air);
                        L_superheat_c_1 = Q_e_one_steam / hout / A / (T_w_one_steam - T_air) * L_cond;
                        L_superheat_c = min(L_superheat_c_1, L_cond);
                        Q_one_c_steam = Q_e_one_steam;
                        break;
                    else
                        if prev_error_T_w_one_steam * error_T_w_one_steam < 0
                            osc_T_w_one_steam = osc_T_w_one_steam + 1;
                            if osc_T_w_one_steam >= 3
                                step_T_w_one_steam = step_T_w_one_steam * 0.5;
                                osc_T_w_one_steam = 0;
                            end
                        else
                            osc_T_w_one_steam = max(0, osc_T_w_one_steam - 0.5);
                        end
                        if abs(error_T_w_one_steam) > 0.3
                            current_step = max(step_T_w_one_steam * 2, 0.005);
                        elseif abs(error_T_w_one_steam) > 0.2
                            current_step = step_T_w_one_steam;
                        else
                            current_step = min(step_T_w_one_steam * 0.7, 0.001);
                        end
                        if Qin > Qout
                            T_w_one_steam = T_w_one_steam + current_step;
                        else
                            T_w_one_steam = T_w_one_steam - current_step;
                        end
                        prev_error_T_w_one_steam = error_T_w_one_steam;
                        counter_T_w_one_steam = counter_T_w_one_steam + 1;
                        if counter_T_w_one_steam > 20000
                            fprintf('T_w_one_steam循环达到最大迭代次数\n');
                            break;
                        end
                    end
                end
            end
             % 两相区壁温确定（传热守恒）
            T_w_two = T_sat_c - 1;
            step_T_w_two = 0.1;
            prev_error_T_w_two = inf;
            osc_T_w_two = 0;
            counter_T_w_two = 0;
            while 1
                h_two_in = 0.729 * (hVL_c * 1000 * 9.8 * k_water^3 * den_water^2 / mu_water / D_cond / (T_sat_c - T_w_two))^0.25;
                Ras = 9.81 * 0.00367 * (T_w_two - T_air) * S_fin^4 / 0.00002 / 0.00002 / D_fin;
                kesai2 = D_fin / D;
                Nus1 = -3.827 + 0.047 * Ras^0.348 * kesai2^0.173 + 1.039 * Ras^0.175 + 2.548 * kesai2^0.009;
                A = L_cond / (0.001 + S_fin) * 2 * pi * (D_fin^2-D^2) / 4 ;
                Qout = Nus1 * A * (T_w_two - T_air) * 0.03 / S_fin + 0.7 * 0.0000000567 * pi * D_fin * L_cond * (T_w_two^4 - T_air^4);
                Qin = (1 /L_cond/pi/D_cond/ h_two_in + Rcon/L_cond)^-1  * (T_sat_c - T_w_two);
                error_T_w_two = (Qin - Qout) / Qin;
                if abs(error_T_w_two) <= 0.001
                    break;
                else
                    if prev_error_T_w_two * error_T_w_two < 0
                        osc_T_w_two = osc_T_w_two + 1;
                        if osc_T_w_two >= 3
                            step_T_w_two = step_T_w_two * 0.5;
                            osc_T_w_two = 0;
                        end
                    else
                        osc_T_w_two = max(0, osc_T_w_two - 0.5);
                    end
                    if abs(error_T_w_two) > 0.15
                        current_step = max(step_T_w_two * 2, 0.005);
                    elseif abs(error_T_w_two) > 0.01
                        current_step = step_T_w_two;
                    else
                        current_step = min(step_T_w_two * 0.7, 0.01);
                    end
                    if Qin < Qout
                        T_w_two = T_w_two - current_step;
                    else
                        T_w_two = T_w_two + current_step;
                    end
                    prev_error_T_w_two = error_T_w_two;
                    counter_T_w_two = counter_T_w_two + 1;
                    if counter_T_w_two > 20000
                        fprintf('T_w_two循环达到最大迭代次数\n');
                        break;
                    end
                end
            end
            % 两相区长度
            hout = Qout / A / (T_w_two - T_air);
            L_twophase_c_1 = m_i * hVL_c * 1000 * x_c / hout / A / (T_w_two - T_air) * L_cond;
            L_twophase_c = min(L_twophase_c_1, L_cond - L_superheat_c);
            if L_twophase_c < 0 || isnan(L_twophase_c) || isinf(L_twophase_c)
                fprintf('错误：L_twophase_c 无效，值为: %.6f\n', L_twophase_c);
                fprintf(' L_twophase_c_1 = %.6f\n', L_twophase_c_1);
                fprintf(' L_cond = %.6f\n', L_cond);
                fprintf(' L_superheat_c = %.6f\n', L_superheat_c);
                error('程序因 L_twophase_c 无效而停止');
            end
            % 过冷区长度
            if L_twophase_c == L_cond - L_superheat_c
                L_subcool_c = 0;
                x1 = x_c * (1 - L_twophase_c / L_twophase_c_1);
            else
                L_subcool_c = L_cond - L_twophase_c - L_superheat_c;
                x1 = 0;
            end
            % 过冷区长度
            if L_subcool_c<=0
                Q_one_c_water=0;
                T_w_one=T_sat_c;
                h_one_in=0;
                Nus2=0;
            elseif L_subcool_c>0
                % 单水相区壁温确定（传热守恒）
            T_w_one = T_sat_c - 1;
            step_T_w_one = 0.1;
            prev_error_T_w_one = inf;
            osc_T_w_one = 0;
            counter_T_w_one = 0;
            while 1
                G = m_i / (pi * D_cond^2 / 4);
                Re_c_one_water=G*D_cond/mu_water;
                Nu= 0.027*Re_c_one_water^0.8*Pr^0.333*0.3^0.25;
                h_one_in=Nu*k_water/D_cond;
                Ras = 9.81 * 0.00367 * (T_w_one - T_air) * S_fin^4 / 0.00002 / 0.00002 / D_fin;
                kesai2 = D_fin / D;
                Nus2 = -3.827 + 0.047 * Ras^0.348 * kesai2^0.173 + 1.039 * Ras^0.175 + 2.548 * kesai2^0.009;
                A = L_cond / (0.001 + S_fin) * 2 * pi * (D_fin^2-D^2) / 4 ;
                Qout = Nus2 * A * (T_w_one - T_air) * 0.03 / S_fin + 0.7 * 0.0000000567 * pi * D_fin * L_subcool_c * (T_w_one^4 - T_air^4);
                Qin = (1 /L_subcool_c/pi/D_cond/ h_one_in + Rcon/L_subcool_c)^-1  * (T_sat_c - T_w_one);
                error_T_w_one = (Qin - Qout) / Qin;
                if abs(error_T_w_one) <= 0.01
                    Q_one_c_water=(Qout+Qin)/2;
                    break;
                else
                    if prev_error_T_w_one * error_T_w_one < 0
                        osc_T_w_one = osc_T_w_one + 1;
                        if osc_T_w_one >= 3
                            step_T_w_one = step_T_w_one * 0.5;
                            osc_T_w_one = 0;
                        end
                    else
                        osc_T_w_one = max(0, osc_T_w_one- 0.5);
                    end
                    if abs(error_T_w_one) > 0.15
                        current_step = max(step_T_w_one * 2, 0.005);
                    elseif abs(error_T_w_one) > 0.05
                        current_step = step_T_w_one;
                    else
                        current_step = min(step_T_w_one * 0.7, 0.01);
                    end
                    if Qin < Qout
                        T_w_one= T_w_one - current_step;
                    else
                        T_w_one = T_w_one + current_step;
                    end
                    prev_error_T_w_one = error_T_w_one;
                    counter_T_w_one = counter_T_w_one + 1;
                    if counter_T_w_one > 20000
                        Q_one_c_water=(Qout+Qin)/2;
                        fprintf('T_w_two循环达到最大迭代次数\n');
                        break;
                    end
                end
            end
           end
 
            % 局部压降进口
            A_tube = pi * (D_cond / 2)^2;
            rho_in = (1+(1-x_c)/x_c*den_steam/den_water)^-1 * den_steam + (1 - (1+(1-x_c)/x_c*den_steam/den_water)^-1) * den_water;
            v_in = m_i / (rho_in * A_tube);
            MF = G^2 / den_water * (den_water / den_steam - 1) * x_c * (1 - x_c) * (1.1 / (2 + 1.5));
            if x_c>0&&x_c<1
                p_in_c = -(1.978 * G^2 / 2 / den_water * (1 + x_c * (den_water / den_steam) - 1) + MF);
            elseif x_c==1
                p_in_c=-1.978* G^2 / 2 / den_steam;
            elseif x_c==0
                p_in_c=-1.978* G^2 / 2 / den_water;
            end
            % 单相区气摩擦压降
            if L_superheat_c == 0
                p_one_c_steam = 0;
                Q_one_c_steam = 0;
            else
                if Re_c_one_steam <= 2300
                    f_one = 64 / Re_c_one_steam;
                else
                    f_one = 0.079 / Re_c_one_steam^0.25;
                end
                p_one_c_steam = -2 * (f_one * (L_superheat_c / D_cond)) * (G_cond^2 / (den_steam));
            end
            % 两相区摩擦压降
            if L_twophase_c > 0
                G = m_i / (pi * D_cond^2 / 4);
                mu_tp=1/(x_c/mu_water+(1-x_c)/mu_steam);
                Re_tp=G*D_cond/mu_tp;
                if Re_tp<2000
                    f_tp=16/Re_tp;
                elseif Re_tp>=2000
                    f_tp=0.079/Re_tp^0.25;
                end
                p_two_c=-2*f_tp*G^2/den_water/D_cond*(L_twophase_c+(x_c+x1)/4*(den_water/den_steam-1)*L_twophase_c);
            else
                fprintf('警告：L_twophase_c = 0，跳过冷凝段两相区积分计算\n');
                p_two_c = 0;
            end
            % 单相区水摩擦压降
            if L_subcool_c == 0
                p_one_c = 0;
            else
                v_c_one_water = m_i / den_water / (pi * D_cond^2 / 4);
                Re_c_one_water = den_water * v_c_one_water * D_cond / mu_water;
                if Re_c_one_water <= 2000
                    f_tp_one = 64 / Re_c_one_water;
                else
                    f_tp_one = 0.079 / Re_c_one_water^0.25;
                end
                p_one_c = -2 * (f_tp_one * (L_subcool_c / D_cond)) * (G_cond^2 / (den_water));
            end
            % 局部压降出口
            A_tube = pi * (D_cond / 2)^2;

            if x1 == 0
                rho_out = den_water;
                v_out = m_i / (rho_out * A_tube);
                p_out_c = -0.5 * (rho_out * v_out^2 / 2);
            elseif x1>0&&x1<1
                rho_out = (1+(1-x1)/x1*den_steam/den_water)^-1 * den_steam + (1 - (1+(1-x1)/x1*den_steam/den_water)^-1) * den_water;
                v_out = m_i / (rho_out * A_tube);
                MF = G^2 / den_water * (den_water / den_steam - 1) * x1 * (1 - x1) * (1.1 / (2 + 1.5));
                p_out_c = -(1.978 * G^2 / 2 / den_water * (1 + x1 * (den_water / den_steam) - 1) + MF);
            elseif x1==1
                p_out_c=-1.978* G^2 / 2 / den_steam;
            end
            pressure_drop_c = p_one_c_steam + p_two_c + p_one_c + p_out_c + p_in_c;
            Q_c_two=m_i * hVL * 1000 * (x_c - x1);
            Q_c = number_tube_c * (Q_c_two+ Q_one_c_steam+Q_one_c_water);
            % ====================== 下降段压降 ======================
            p_down_g = 9.81 * den_water * L_down * cos(omega) * H_down+9.81 * den_steam * L_down * cos(omega) *(1- H_down);
            v_down_water = m_all / den_water / (D_down^2 * pi / 4);
            Re_down_water = den_water * v_down_water * D_down / mu_water;
            if Re_down_water <= 2300
                f_down = 64 / Re_down_water;
            else
                f_down = 0.3164 / Re_down_water^0.25;
            end
            p_down_f = -(f_down * L_down / D_down) * (den_water * v_down_water^2 / 2);
            p_down = p_down_f + p_down_g;
            % 压降最终结果
            final_pressure_drop = p_down + pressure_drop_c + p_rise + pressure_drop_e;
            % ====================== 充液率计算 ======================
            volume_e=Dcon^2 * pi / 4 * L_evapor * number_tube_e + D_down^2 * pi / 4 * (Dcon * (2 * number_tube_e - 1))+D_rise^2 * pi / 4 * (Dcon * (2 * number_tube_e - 1));
            volume_r=D_rise^2 * pi / 4 * L_rise;
            volume_c= D_cond^2 * pi / 4 * L_cond * number_tube_c + D_rise^2 * pi / 4 * (number_tube_c * (D_cond + S_cond))+D_down^2 * pi / 4 * (number_tube_c * (D_cond + S_cond));
            volume_d= D_down^2 * pi / 4 * L_down+D_down^2 * pi / 4 *3.364;
            volume_all = volume_e+volume_r+ volume_c+volume_d;
            A = pi * (Dcon / 2)^2;
            xin = 0;
            xout = x;
            rho_g = den_steam;
            rho_l = den_water;
            L = L_twophase;
            if L <= 0
                fprintf('警告：湿蒸汽质量计算中 L=%.6f，跳过计算\n', L);
                m_e_two = 0;
            else
                m_e_two = calculate_wet_steam_mass(L, A, xin, xout, rho_g, rho_l);
            end
            A = pi * (D_cond / 2)^2;
            xin = x;
            xout = x1;
            rho_g = den_steam;
            rho_l = den_water;
            L = L_twophase_c;
            if L <= 0
                fprintf('警告：冷凝段湿蒸汽质量计算中 L=%.6f，跳过计算\n', L);
                m_c_two = 0;
            else
                m_c_two = calculate_wet_steam_mass(L, A, xin, xout, rho_g, rho_l);
            end
            m_e = D_down^2 * pi / 4 * (Dcon * (2 * number_tube_e - 1)) * den_water_subcooling + Dcon^2 * pi / 4 * L_subcool * number_tube_e * (den_water_subcooling + den_water) / 2 + m_e_two * number_tube_e + D_rise^2 * pi / 4 * (Dcon * (2 * number_tube_e - 1)) * rho_m;
            m_r = D_rise^2 * pi / 4 * L_rise *rho_m;
            alpha1 = 1 / (1 + (1 - x1) / x1 * den_steam / den_water);
            rho_m1 = den_steam * alpha1 + den_water * (1 - alpha1);
            m_c = D_rise^2 * pi / 4 * (number_tube_c * (D_cond + S_cond)) * rho_m + D_down^2 * pi / 4 * (number_tube_c * (D_cond + S_cond)) * rho_m1 + L_superheat_c * pi * D_cond^2 / 4 * den_steam * number_tube_c + L_subcool_c * pi * D_cond^2 / 4 * den_water * number_tube_c + number_tube_c * m_c_two;
            m_d = den_water_subcooling * D_down^2 * pi / 4 * L_down * H_down+3.364*pi*D_down^2/4*den_water_subcooling;
            P_298 = IAPWS_IF97('psat_T', 298);
            den_water_298 = 1 / IAPWS_IF97('vL_p', P_298);
            volume_e_1=m_e/den_water_298;
            volume_r_1=m_r/den_water_298;
            volume_c_1= m_c/den_water_298;
            volume_d_1= m_d/den_water_298;
            volume_calculate = (m_e + m_d + m_c + m_r) / den_water_298;
            filling_rate_1 = volume_calculate / volume_all * 100;
            % ====================== H_down 自适应步长控制 ======================
            error_H_down = (filling_rate_1 - filling_rate) / filling_rate;

            if abs(error_H_down) <= 0.001
                fprintf('跳出充液率循环！%d\n', counter_H_down);
                break;
            else
                if prev_error_H_down_inner * error_H_down < 0
                    osc_H_down_inner = osc_H_down_inner + 1;
                    if osc_H_down_inner >= 2
                        step_H_down_inner = step_H_down_inner * 0.5;
                        osc_H_down_inner = 0;
                        fprintf('H_down检测到振荡，步长减小为: %.4f\n', step_H_down_inner);
                    end
                else
                    osc_H_down_inner = 0;
                end
                if abs(error_H_down) > 0.2
                    current_step = max(step_H_down_inner * 2, 0.1);
                elseif abs(error_H_down) > 0.05
                    current_step = step_H_down_inner;
                else
                    current_step = min(step_H_down_inner * 0.7, 0.001);
                end
                if error_H_down < 0
                    H_down = H_down + current_step;
                else
                    H_down = H_down - current_step;
                end

                prev_error_H_down_inner = error_H_down;
                counter_H_down = counter_H_down + 1;
                H_down = max(H_down, 0);
                H_down = min(H_down, 1);
                if H_down==0||H_down==1
                    fprintf('H_down 撞边界: H_down=%.3f, iter=%d, err=%.4f, filling=%.2f%%\n', ...
                        H_down, counter_H_down, error_H_down, filling_rate_1);
                    fprintf('T_sat: %.4f\n', T_sat);
                    fprintf('T_subcooling: %.4f\n', T_subcooling);
                    fprintf('m_all: %.4f\n', m_all);
                    fprintf('L_subcool: %.4f\n', L_subcool);
                    fprintf('Re_e_one_water: %.4f\n', Re_e_one_water);
                    fprintf('Nu_e_one_water: %.4f\n', Nu_e_one_water);
                    
                    break;
                end

                if counter_H_down > 1000
                    fprintf('充液率循环达到最大迭代次数，当前误差: %.4f\n', error_H_down);
                    break;
                end
            end
        end % H_down while
        % ===================== m_all 求解：括区间 + 二分（稳定收敛）====================
        dp = final_pressure_drop;               % 目标：dp -> 0
        error_m_all = dp / tol_dp;              % 归一化误差（用于打印/监视）

        % 记录最小 |Δp| 点（用于函数不连续/噪声时兜底）
        if abs(dp) < best_abs_dp
            best_abs_dp = abs(dp);
            m_best = m_all;
            dp_best = dp;
        end

        if abs(dp) <= tol_dp
            fprintf('跳出压降循环！%d, m_all=%.6f, Δp=%.2f Pa\n', counter_m_all, m_all, dp);
            break;
        else
            % 上一次点（用于形成括区间/自适应预搜索步长）
            dp_prev_old = dp_prev;
            m_prev_old  = m_prev;

            % 1) 尝试形成括区间（符号相反）
            if ~isnan(dp_prev_old) && (~have_bracket) && (dp_prev_old * dp < 0)
                have_bracket = true;
                if m_prev_old < m_all
                    m_lo = m_prev_old;  dp_lo = dp_prev_old;
                    m_hi = m_all;       dp_hi = dp;
                else
                    m_lo = m_all;       dp_lo = dp;
                    m_hi = m_prev_old;  dp_hi = dp_prev_old;
                end
                fprintf('m_all 已括到区间: [%.9f, %.9f] kg/s (Δp_lo=%.2f Pa, Δp_hi=%.2f Pa)\n', m_lo, m_hi, dp_lo, dp_hi);
                fprintf('p_down_g: %.4f\n', p_down_g);
            end

            % 2) 计算新的 m_all
            if have_bracket
                % 缩小括区间
                if dp_lo * dp < 0
                    m_hi = m_all;  dp_hi = dp;
                else
                    m_lo = m_all;  dp_lo = dp;
                end

                m_all_new = 0.5 * (m_lo + m_hi);
                fprintf('m_all 二分更新: %.9f (bracket=[%.9f, %.9f], Δp=%.2f Pa)\n', m_all_new, m_lo, m_hi, dp);
                if abs(m_hi - m_lo) <= tol_m_all
                    % 括区间已非常窄，但Δp仍未达到容差：通常意味着 dp(m) 存在不连续/数值噪声
                    cand_m = [m_lo, m_hi, m_all];
                    cand_dp = [dp_lo, dp_hi, dp];
                    [~, idx_best] = min(abs(cand_dp));
                    m_all = cand_m(idx_best);
                    dp_sel = cand_dp(idx_best);
                    fprintf('m_all 括区间宽度 < tol_m_all=%.2e kg/s，但Δp未收敛；采用最小|Δp|点: m_all=%.9f, Δp=%.2f Pa\n', tol_m_all, m_all, dp_sel);
                    fprintf('p_g_one_e: %.4f\n', p_g_one_e);
                    fprintf('p_g_two_e: %.4f\n', p_g_two_e);
                    fprintf('p_out_e: %.4f\n', p_out_e);
                    fprintf('p_rise_f: %.4f\n', p_rise_f);
                    fprintf('p_rise_g: %.4f\n', p_rise_g);
                    fprintf('p_one_c_steam: %.4f\n', p_one_c_steam);
                    fprintf('p_two_c: %.4f\n', p_two_c);
                    fprintf('p_one_c: %.4f\n', p_one_c);
                    fprintf('p_out_c: %.4f\n', p_out_c);
                    fprintf('p_out_e: %.4f\n', p_out_e);
                    fprintf('p_in_c: %.4f\n', p_in_c);
        fprintf('p_down_g: %.4f\n', p_down_g);
        fprintf('p_down_f: %.4f\n', p_down_f);

                    break;
                end
            else
                % 尚未括区间：做单向预搜索，并根据误差趋势自适应调整步长
                if ~isnan(dp_prev_old)
                    if abs(dp) < abs(dp_prev_old)
                        step_m_all_inner = min(step_m_all_inner * 1.2, step_m_all_max);
                    else
                        step_m_all_inner = max(step_m_all_inner * 0.5, step_m_all_min);
                    end
                end

                % dp>0 => m_all 偏小，需要增大；dp<0 => m_all 偏大，需要减小
                m_all_new = m_all + sign(dp) * step_m_all_inner;
                fprintf('m_all 搜索更新: %.9f (step=%.6f, Δp=%.2f Pa)\n', m_all_new, step_m_all_inner, dp);
                fprintf('Re_e_one_water: %.4f\n', Re_e_one_water);
            end

            % 3) 更新历史点并做物理范围保护
            m_prev = m_all;
            dp_prev = dp;
            m_all = m_all_new;
            m_all = max(m_all, 0.01);
            m_all = min(m_all, 3);

            prev_error_m_all_inner = error_m_all;
            counter_m_all = counter_m_all + 1;
            if counter_m_all > max_iter_m_all
                fprintf('压降循环达到最大迭代次数，当前误差: %.4f (Δp = %.2f Pa)\n', error_m_all, dp);
                fprintf('使用最小|Δp|点作为输出: m_all=%.9f, Δp=%.2f Pa\n', m_best, dp_best);
                m_all = m_best;
                break;
            end
        end
    end % m_all while
    
    % ====================== 新增：过冷度计算及循环判断 ======================
    % 根据能量守恒计算冷凝段真实的出口水温 T_out_c
    cp_water_cond = IAPWS_IF97('cp_ph', P_c, hLsat_c); % 提取冷凝压力下的水比热容
    m_i_c = m_all / number_tube_c; % 单根冷凝管的质量流量
    
    if L_subcool_c > 0
        % 过冷段放热公式: Q_one_c_water = m_i_c * cp_water_cond * (T_sat_c - T_out_c) * 1000
        T_out_c = T_sat_c - Q_one_c_water / (m_i_c * cp_water_cond * 1000);
    else
        % 冷凝段没有过冷区，出口即为饱和温度
        T_out_c = T_sat_c; 
    end
    
    % 判断蒸发段进口温度（即上一轮假设的 T_subcooling）与算出的冷凝段出口温度的误差
    error_T_sub = abs(T_subcooling - T_out_c);
    
    if error_T_sub <= 0.1
        fprintf('跳出过冷度循环！迭代次数: %d, T_subcooling 收敛于: %.2f K\n', counter_T_sub, T_subcooling);
        break; % 满足收敛条件（<0.1℃），跳出过冷度循环，去进行 T_sat 校核
    else
        % 更新 T_subcooling 进入下一次迭代 (引入0.5的松弛因子防止数值左右振荡)
        T_subcooling = 0.5 * T_subcooling + 0.5 * T_out_c;
        counter_T_sub = counter_T_sub + 1;
        
        if counter_T_sub > 100
            fprintf('警告：过冷度循环达到最大迭代次数100次，强行跳出当前误差: %.3f ℃\n', error_T_sub);
            break;
        end
    end
end % T_subcooling while (新增过冷度循环结束)
    
    % ====================== T_sat 监视器更新 ======================
    error_T_sat = (Q_e - Q_c) / Q_c;
    
    % ---- 统一监视器：记录所有变量（H_down, m_all, 压降分量, 体积, 干度, 额外变量, 热量分量） ----
    if enable_monitor
        % 确保所有监视器图形有效（若未创建或已关闭则重新创建）
        if ~exist('mon','var') || ~isstruct(mon) || ~isfield(mon,'ln_H') || ~isgraphics(mon.ln_H,'animatedline')
            mon = init_convergence_monitor();
        end
        if ~exist('mon_tsat','var') || ~isstruct(mon_tsat) || ~isfield(mon_tsat,'ln_Tsat') || ~isgraphics(mon_tsat.ln_Tsat,'animatedline')
            mon_tsat = init_Tsat_monitor();
        end
        if ~exist('mon_comp','var') || ~isstruct(mon_comp) || ~isfield(mon_comp,'ln_p_in_e') || ~isgraphics(mon_comp.ln_p_in_e,'animatedline')
            mon_comp = init_components_monitor();
        end
        if ~exist('mon_vol','var') || ~isstruct(mon_vol) || ~isfield(mon_vol,'ln_vol_e') || ~isgraphics(mon_vol.ln_vol_e,'animatedline')
            mon_vol = init_volume_monitor();
        end
        if ~exist('mon_x','var') || ~isstruct(mon_x) || ~isfield(mon_x,'ln_x') || ~isgraphics(mon_x.ln_x,'animatedline')
            mon_x = init_x_monitor();
        end
        if ~exist('mon_extra','var') || ~isstruct(mon_extra) || ~isfield(mon_extra,'ln_x1') || ~isgraphics(mon_extra.ln_x1,'animatedline')
            mon_extra = init_extra_monitor();
        end
        % 新增热量监视器
        if ~exist('mon_heat','var') || ~isstruct(mon_heat) || ~isfield(mon_heat,'ln_Q_e_two') || ~isgraphics(mon_heat.ln_Q_e_two,'animatedline')
            mon_heat = init_heat_monitor();
        end

        % 当前迭代序号（动态追加，索引为当前长度+1）
        iter_total = length(hist_T_sat) + 1;

        % ----- 记录 T_sat 相关 -----
        hist_T_sat(iter_total,1) = T_sat;
        hist_err_T_sat(iter_total,1) = error_T_sat;
        hist_Q_e(iter_total,1) = Q_e;
        hist_Q_c(iter_total,1) = Q_c;

        addpoints(mon_tsat.ln_Tsat, iter_total, T_sat);
        addpoints(mon_tsat.ln_eTsat, iter_total, max(abs(error_T_sat), eps));
        addpoints(mon_tsat.ln_Qe, iter_total, Q_e);
        addpoints(mon_tsat.ln_Qc, iter_total, Q_c);

        % ----- 记录 H_down 相关 -----
        hist_H_down(iter_total,1) = H_down;
        hist_err_H_down(iter_total,1) = error_H_down;
        hist_fill(iter_total,1) = filling_rate_1;

        addpoints(mon.ln_H, iter_total, H_down);
        addpoints(mon.ln_eH, iter_total, max(abs(error_H_down), eps));
        addpoints(mon.ln_fill, iter_total, filling_rate_1);

        % ----- 记录 m_all 相关 -----
        hist_m_all(iter_total,1) = m_all;
        hist_err_m_all(iter_total,1) = dp / tol_dp;
        hist_dp(iter_total,1) = dp;
        hist_T_sat_for_m(iter_total,1) = T_sat;
        hist_T_subcool_for_m(iter_total,1) = T_subcooling;

        addpoints(mon.ln_m, iter_total, m_all);
        addpoints(mon.ln_em, iter_total, max(abs(dp / tol_dp), eps));
        addpoints(mon.ln_dp, iter_total, max(abs(dp), eps));

        % ----- 记录压降分量 -----
        hist_p_in_e(iter_total,1) = p_in_e;
        hist_p_one_e_water(iter_total,1) = p_one_e_water;
        hist_p_two_e(iter_total,1) = p_two_e;
        hist_p_one_e_steam(iter_total,1) = p_one_e_steam;
        hist_p_g_one_e(iter_total,1) = p_g_one_e;
        hist_p_g_two_e(iter_total,1) = p_g_two_e;
        hist_p_out_e(iter_total,1) = p_out_e;
        hist_p_rise_f(iter_total,1) = p_rise_f;
        hist_p_rise_g(iter_total,1) = p_rise_g;
        hist_p_one_c_steam(iter_total,1) = p_one_c_steam;
        hist_p_two_c(iter_total,1) = p_two_c;
        hist_p_one_c(iter_total,1) = p_one_c;
        hist_p_out_c(iter_total,1) = p_out_c;
        hist_p_in_c(iter_total,1) = p_in_c;
        hist_p_down_f(iter_total,1) = p_down_f;
        hist_p_down_g(iter_total,1) = p_down_g;

        addpoints(mon_comp.ln_p_in_e, iter_total, p_in_e);
        addpoints(mon_comp.ln_p_one_e_water, iter_total, p_one_e_water);
        addpoints(mon_comp.ln_p_two_e, iter_total, p_two_e);
        addpoints(mon_comp.ln_p_one_e_steam, iter_total, p_one_e_steam);
        addpoints(mon_comp.ln_p_g_one_e, iter_total, p_g_one_e);
        addpoints(mon_comp.ln_p_g_two_e, iter_total, p_g_two_e);
        addpoints(mon_comp.ln_p_out_e, iter_total, p_out_e);
        addpoints(mon_comp.ln_p_rise_f, iter_total, p_rise_f);
        addpoints(mon_comp.ln_p_rise_g, iter_total, p_rise_g);
        addpoints(mon_comp.ln_p_one_c_steam, iter_total, p_one_c_steam);
        addpoints(mon_comp.ln_p_two_c, iter_total, p_two_c);
        addpoints(mon_comp.ln_p_one_c, iter_total, p_one_c);
        addpoints(mon_comp.ln_p_out_c, iter_total, p_out_c);
        addpoints(mon_comp.ln_p_in_c, iter_total, p_in_c);
        addpoints(mon_comp.ln_p_down_f, iter_total, p_down_f);
        addpoints(mon_comp.ln_p_down_g, iter_total, p_down_g);

        % ----- 记录体积量 -----
        hist_volume_e_1(iter_total,1) = volume_e_1;
        hist_volume_r_1(iter_total,1) = volume_r_1;
        hist_volume_c_1(iter_total,1) = volume_c_1;
        hist_volume_d_1(iter_total,1) = volume_d_1;

        addpoints(mon_vol.ln_vol_e, iter_total, volume_e_1);
        addpoints(mon_vol.ln_vol_r, iter_total, volume_r_1);
        addpoints(mon_vol.ln_vol_c, iter_total, volume_c_1);
        addpoints(mon_vol.ln_vol_d, iter_total, volume_d_1);

        % ----- 记录干度 -----
        hist_x(iter_total,1) = x;
        addpoints(mon_x.ln_x, iter_total, x);

        % ----- 记录额外变量 -----
        hist_x1(iter_total,1) = x1;
        hist_rho_m(iter_total,1) = rho_m;
        hist_rho_m1(iter_total,1) = rho_m1;
        hist_L_superheat_c(iter_total,1) = L_superheat_c;
        hist_L_subcool_c(iter_total,1) = L_subcool_c;
        hist_L_twophase_c(iter_total,1) = L_twophase_c;
        hist_m_c_two(iter_total,1) = m_c_two;

        addpoints(mon_extra.ln_x1, iter_total, x1);
        addpoints(mon_extra.ln_rho_m, iter_total, rho_m);
        addpoints(mon_extra.ln_rho_m1, iter_total, rho_m1);
        addpoints(mon_extra.ln_L_superheat_c, iter_total, L_superheat_c);
        addpoints(mon_extra.ln_L_subcool_c, iter_total, L_subcool_c);
        addpoints(mon_extra.ln_L_twophase_c, iter_total, L_twophase_c);
        addpoints(mon_extra.ln_m_c_two, iter_total, m_c_two);

        % ----- 新增：记录热量分量 -----
        hist_Q_e_two(iter_total,1) = Q_e_two;
        hist_Q_e_one_steam(iter_total,1) = Q_e_one_steam;
        hist_Q_c_two(iter_total,1) = Q_c_two;
        hist_Q_one_c_steam(iter_total,1) = Q_one_c_steam;
        hist_Q_one_c_water(iter_total,1) = Q_one_c_water;

        addpoints(mon_heat.ln_Q_e_two, iter_total, Q_e_two);
        addpoints(mon_heat.ln_Q_e_one_steam, iter_total, Q_e_one_steam);
        addpoints(mon_heat.ln_Q_c_two, iter_total, Q_c_two);
        addpoints(mon_heat.ln_Q_one_c_steam, iter_total, Q_one_c_steam);
        addpoints(mon_heat.ln_Q_one_c_water, iter_total, Q_one_c_water);

        % 每次迭代都刷新图形，实现实时动态显示
        drawnow limitrate;
    end
    
    if abs(Q_e - Q_c) / Q_c <= 0.001
        Q=(Q_e + Q_c)/2;
        fprintf('跳出传热校核循环！%d\n', counter_T_sat);
        break;
    else
        if prev_error_T_sat * error_T_sat < 0
            osc_T_sat = osc_T_sat + 1;
            if osc_T_sat >= 2
                step_T_sat = step_T_sat * 0.5;
                osc_T_sat = 0;
                fprintf('T_sat检测到振荡，步长减小为: %.4f\n', step_T_sat);
            end
        else
            osc_T_sat = 0;
        end
        if abs(error_T_sat) > 0.2
            current_step = min(step_T_sat * 1.5, 2.5);
        elseif abs(error_T_sat) > 0.01
            current_step = step_T_sat;
        else
            current_step = min(step_T_sat * 0.7, 0.01);
        end
        if Q_e - Q_c < 0
            T_sat = T_sat - current_step;
        else
            T_sat = T_sat + current_step;
        end
        prev_error_T_sat = error_T_sat;
        counter_T_sat = counter_T_sat + 1;
        if counter_T_sat > 1000
            fprintf('T_sat循环达到最大迭代次数，当前误差: %.4f\n', error_T_sat);
            break;
        end
    end
end % T_sat while
q_formula_1=Q*2/number_tube_e/pi^2/D_vessel/D;
if abs((q_formula_1-q_formula)/q_formula)<=0.01
    break;
else
    q_formula=q_formula_1;

end
end

% =================== 后处理：收敛曲线汇总（静态图） ===================
if enable_monitor
    drawnow;
    
    % H_down & m_all 总结图
    if ~isempty(hist_H_down)
        fig_sum = figure('Name','Convergence Summary (H_down & m_all)','Color','w','Position',[50 600 600 400]);
        tl2 = tiledlayout(fig_sum,2,2,'Padding','compact','TileSpacing','compact');

        ax1s = nexttile(tl2,1); 
        plot(ax1s, 1:length(hist_H_down), hist_H_down, '-'); 
        grid(ax1s,'on');
        title(ax1s,'H\_down history'); xlabel(ax1s,'Iter'); ylabel(ax1s,'H\_down');

        ax2s = nexttile(tl2,2); 
        semilogy(ax2s, 1:length(hist_H_down), max(abs(hist_err_H_down), eps), '-'); 
        grid(ax2s,'on');
        title(ax2s,'|error\_H\_down|'); xlabel(ax2s,'Iter'); ylabel(ax2s,'|error|');
    end
    
    if ~isempty(hist_m_all)
        if ~exist('fig_sum', 'var') || ~isvalid(fig_sum)
            fig_sum = figure('Name','Convergence Summary (H_down & m_all)','Color','w','Position',[50 600 600 400]);
            tl2 = tiledlayout(fig_sum,2,2,'Padding','compact','TileSpacing','compact');
        end
        
        ax3s = nexttile(tl2,3); 
        plot(ax3s, 1:length(hist_m_all), hist_m_all, '-'); 
        grid(ax3s,'on');
        title(ax3s,'m\_all history'); xlabel(ax3s,'Iter'); ylabel(ax3s,'m\_all (kg/s)');

        ax4s = nexttile(tl2,4); grid(ax4s,'on');
        yyaxis(ax4s,'left'); 
        semilogy(ax4s, 1:length(hist_m_all), max(abs(hist_err_m_all), eps), '-'); 
        ylabel(ax4s,'|\Delta p|/tol\_dp');
        yyaxis(ax4s,'right'); 
        semilogy(ax4s, 1:length(hist_m_all), max(abs(hist_dp), eps), '-'); 
        ylabel(ax4s,'|\Delta p| (Pa)');
        title(ax4s,'m\_all: |error| and |\Delta p|'); xlabel(ax4s,'Iter');
    end
    
    % T_sat 总结图
    if ~isempty(hist_T_sat)
        fig_tsat = figure('Name','Convergence Summary (T_sat)','Color','w','Position',[670 600 600 400]);
        tl_tsat = tiledlayout(fig_tsat,2,2,'Padding','compact','TileSpacing','compact');
        
        ax1t = nexttile(tl_tsat,1); 
        plot(ax1t, 1:length(hist_T_sat), hist_T_sat, '-'); 
        grid(ax1t,'on');
        title(ax1t,'T\_sat history'); xlabel(ax1t,'Iter'); ylabel(ax1t,'T\_sat (K)');
        
        ax2t = nexttile(tl_tsat,2); 
        semilogy(ax2t, 1:length(hist_T_sat), max(abs(hist_err_T_sat), eps), '-'); 
        grid(ax2t,'on');
        title(ax2t,'|error\_T\_sat|'); xlabel(ax2t,'Iter'); ylabel(ax2t,'|error|');
        
        ax3t = nexttile(tl_tsat,3); 
        plot(ax3t, 1:length(hist_T_sat), hist_Q_e, '-', ...
             1:length(hist_T_sat), hist_Q_c, '--'); 
        grid(ax3t,'on');
        title(ax3t,'Q\_e & Q\_c history'); xlabel(ax3t,'Iter'); ylabel(ax3t,'Heat Transfer (W)');
        legend(ax3t,{'Q_e','Q_c'});
        
        ax4t = nexttile(tl_tsat,4); 
        plot(ax4t, 1:length(hist_T_sat), hist_Q_e - hist_Q_c, '-'); 
        grid(ax4t,'on');
        title(ax4t,'Q\_e - Q\_c'); xlabel(ax4t,'Iter'); ylabel(ax4t,'\Delta Q (W)');
    end

    % 压降分量静态汇总图
    if ~isempty(hist_p_in_e)
        fig_comp = figure('Name','Pressure Drop Components History','Color','w','Position',[1290 600 600 400]);
        tl_comp = tiledlayout(fig_comp,2,2,'Padding','compact','TileSpacing','compact');
        
        % 子图1
        axc1 = nexttile(tl_comp,1);
        plot(axc1, 1:length(hist_p_in_e), hist_p_in_e, 'r-', ...
             1:length(hist_p_in_e), hist_p_one_e_water, 'g-', ...
             1:length(hist_p_in_e), hist_p_one_e_steam, 'b-');
        legend(axc1, {'p\_in\_e','p\_one\_e\_water','p\_one\_e\_steam'});
        grid(axc1,'on');
        title(axc1,'Evaporator: inlet & single-phase');
        xlabel(axc1,'Iter'); ylabel(axc1,'Pressure drop (Pa)');
        
        % 子图2
        axc2 = nexttile(tl_comp,2);
        plot(axc2, 1:length(hist_p_two_e), hist_p_two_e, 'r-', ...
             1:length(hist_p_g_one_e), hist_p_g_one_e, 'g-', ...
             1:length(hist_p_g_two_e), hist_p_g_two_e, 'b-', ...
             1:length(hist_p_out_e), hist_p_out_e, 'm-');
        legend(axc2, {'p\_two\_e','p\_g\_one\_e','p\_g\_two\_e','p\_out\_e'});
        grid(axc2,'on');
        title(axc2,'Evaporator: two-phase & gravity & outlet');
        xlabel(axc2,'Iter'); ylabel(axc2,'Pressure drop (Pa)');
        
        % 子图3
        axc3 = nexttile(tl_comp,3);
        plot(axc3, 1:length(hist_p_rise_f), hist_p_rise_f, 'r-', ...
             1:length(hist_p_rise_g), hist_p_rise_g, 'g-', ...
             1:length(hist_p_one_c_steam), hist_p_one_c_steam, 'b-', ...
             1:length(hist_p_two_c), hist_p_two_c, 'm-');
        legend(axc3, {'p\_rise\_f','p\_rise\_g','p\_one\_c\_steam','p\_two\_c'});
        grid(axc3,'on');
        title(axc3,'Riser & Condenser two-phase');
        xlabel(axc3,'Iter'); ylabel(axc3,'Pressure drop (Pa)');
        
        % 子图4
        axc4 = nexttile(tl_comp,4);
        plot(axc4, 1:length(hist_p_one_c), hist_p_one_c, 'r-', ...
             1:length(hist_p_out_c), hist_p_out_c, 'g-', ...
             1:length(hist_p_in_c), hist_p_in_c, 'b-', ...
             1:length(hist_p_down_f), hist_p_down_f, 'c-', ...
             1:length(hist_p_down_g), hist_p_down_g, 'm-');
        legend(axc4, {'p\_one\_c','p\_out\_c','p\_in\_c','p\_down\_f','p\_down\_g'});
        grid(axc4,'on');
        title(axc4,'Condenser single-phase & Downcomer');
        xlabel(axc4,'Iter'); ylabel(axc4,'Pressure drop (Pa)');
    end

    % 体积量静态汇总图
    if ~isempty(hist_volume_e_1)
        fig_vol = figure('Name','Volume Components History','Color','w','Position',[50 100 600 400]);
        tl_vol = tiledlayout(fig_vol,1,1,'Padding','compact','TileSpacing','compact');
        axv = nexttile(tl_vol);
        plot(axv, 1:length(hist_volume_e_1), hist_volume_e_1, 'r-', ...
             1:length(hist_volume_r_1), hist_volume_r_1, 'g-', ...
             1:length(hist_volume_c_1), hist_volume_c_1, 'b-', ...
             1:length(hist_volume_d_1), hist_volume_d_1, 'm-', 'LineWidth',1.5);
        legend(axv, {'volume\_e\_1','volume\_r\_1','volume\_c\_1','volume\_d\_1'});
        grid(axv,'on');
        title(axv,'Volume components history');
        xlabel(axv,'Iter'); ylabel(axv,'Volume (m^3)');
    end

    % 干度静态汇总图
    if ~isempty(hist_x)
        fig_x = figure('Name','Quality History','Color','w','Position',[670 100 600 400]);
        tl_x = tiledlayout(fig_x,1,1,'Padding','compact','TileSpacing','compact');
        axx = nexttile(tl_x);
        plot(axx, 1:length(hist_x), hist_x, 'k-', 'LineWidth',1.5);
        grid(axx,'on');
        title(axx,'Quality x history');
        xlabel(axx,'Iter'); ylabel(axx,'x');
    end

    % 新增变量静态汇总图
    if ~isempty(hist_x1)
        fig_extra = figure('Name','Extra Variables History','Color','w','Position',[1290 100 600 400]);
        tl_extra = tiledlayout(fig_extra,2,2,'Padding','compact','TileSpacing','compact');
        
        % 子图1: x1 和 m_c_two
        axe1 = nexttile(tl_extra,1);
        yyaxis(axe1,'left');
        plot(axe1, 1:length(hist_x1), hist_x1, 'r-', 'LineWidth',1.5);
        ylabel(axe1,'x1');
        yyaxis(axe1,'right');
        plot(axe1, 1:length(hist_m_c_two), hist_m_c_two, 'b-', 'LineWidth',1.5);
        ylabel(axe1,'m\_c\_two (kg)');
        grid(axe1,'on');
        title(axe1,'x1 & m\_c\_two');
        xlabel(axe1,'Iter');
        legend(axe1,{'x1','m\_c\_two'},'Location','best');
        
        % 子图2: rho_m 和 rho_m1
        axe2 = nexttile(tl_extra,2);
        plot(axe2, 1:length(hist_rho_m), hist_rho_m, 'g-', 'LineWidth',1.5);
        hold(axe2,'on');
        plot(axe2, 1:length(hist_rho_m1), hist_rho_m1, 'm-', 'LineWidth',1.5);
        grid(axe2,'on');
        title(axe2,'rho\_m & rho\_m1');
        xlabel(axe2,'Iter'); ylabel(axe2,'Density (kg/m^3)');
        legend(axe2,{'rho\_m','rho\_m1'},'Location','best');
        
        % 子图3: L_superheat_c, L_subcool_c, L_twophase_c
        axe3 = nexttile(tl_extra,3);
        plot(axe3, 1:length(hist_L_superheat_c), hist_L_superheat_c, 'b-', 'LineWidth',1.5);
        hold(axe3,'on');
        plot(axe3, 1:length(hist_L_subcool_c), hist_L_subcool_c, 'm-', 'LineWidth',1.5);
        plot(axe3, 1:length(hist_L_twophase_c), hist_L_twophase_c, 'c-', 'LineWidth',1.5);
        grid(axe3,'on');
        title(axe3,'Condenser lengths');
        xlabel(axe3,'Iter'); ylabel(axe3,'Length (m)');
        legend(axe3,{'L\_superheat\_c','L\_subcool\_c','L\_twophase\_c'},'Location','best');
        
        % 子图4: 留空
        axe4 = nexttile(tl_extra,4);
        axis(axe4,'off');
    end

    % 新增热量分量静态汇总图
    if ~isempty(hist_Q_e_two)
        fig_heat = figure('Name','Heat Transfer Components History','Color','w','Position',[50 600 600 400]);
        tl_heat = tiledlayout(fig_heat,2,2,'Padding','compact','TileSpacing','compact');
        
        % 子图1: 蒸发段两相和过热
        axh1 = nexttile(tl_heat,1);
        plot(axh1, 1:length(hist_Q_e_two), hist_Q_e_two, 'r-', 'LineWidth',1.5);
        hold(axh1,'on');
        plot(axh1, 1:length(hist_Q_e_one_steam), hist_Q_e_one_steam, 'b-', 'LineWidth',1.5);
        grid(axh1,'on');
        title(axh1,'Evaporator: Q\_e\_two & Q\_e\_one\_steam');
        xlabel(axh1,'Iter'); ylabel(axh1,'Heat Transfer (W)');
        legend(axh1,{'Q\_e\_two','Q\_e\_one\_steam'},'Location','best');
        
        % 子图2: 冷凝段两相
        axh2 = nexttile(tl_heat,2);
        plot(axh2, 1:length(hist_Q_c_two), hist_Q_c_two, 'g-', 'LineWidth',1.5);
        grid(axh2,'on');
        title(axh2,'Condenser: Q\_c\_two');
        xlabel(axh2,'Iter'); ylabel(axh2,'Heat Transfer (W)');
        
        % 子图3: 冷凝段过热气
        axh3 = nexttile(tl_heat,3);
        plot(axh3, 1:length(hist_Q_one_c_steam), hist_Q_one_c_steam, 'm-', 'LineWidth',1.5);
        grid(axh3,'on');
        title(axh3,'Condenser: Q\_one\_c\_steam');
        xlabel(axh3,'Iter'); ylabel(axh3,'Heat Transfer (W)');
        
        % 子图4: 冷凝段过冷水
        axh4 = nexttile(tl_heat,4);
        plot(axh4, 1:length(hist_Q_one_c_water), hist_Q_one_c_water, 'c-', 'LineWidth',1.5);
        grid(axh4,'on');
        title(axh4,'Condenser: Q\_one\_c\_water');
        xlabel(axh4,'Iter'); ylabel(axh4,'Heat Transfer (W)');
    end

    if save_history_to_csv
        if ~isempty(hist_m_all)
            Tm = table((1:length(hist_m_all))', hist_m_all, hist_err_m_all, hist_dp, hist_T_sat_for_m, hist_T_subcool_for_m, ...
                'VariableNames',{'iter','m_all','err_m_all','dp','T_sat','T_subcooling'});
            writetable(Tm,'m_all_history.csv');
        end
        if ~isempty(hist_H_down)
            Th = table((1:length(hist_H_down))', hist_H_down, hist_err_H_down, hist_fill, ...
                'VariableNames',{'iter','H_down','err_H_down','filling_rate_1'});
            writetable(Th,'H_down_history.csv');
        end
        if ~isempty(hist_T_sat)
            Ttsat = table((1:length(hist_T_sat))', hist_T_sat, hist_err_T_sat, hist_Q_e, hist_Q_c, ...
                'VariableNames',{'iter','T_sat','err_T_sat','Q_e','Q_c'});
            writetable(Ttsat,'T_sat_history.csv');
        end
        % 可选：保存热量分量历史
        if ~isempty(hist_Q_e_two)
            Thheat = table((1:length(hist_Q_e_two))', hist_Q_e_two, hist_Q_e_one_steam, hist_Q_c_two, hist_Q_one_c_steam, hist_Q_one_c_water, ...
                'VariableNames',{'iter','Q_e_two','Q_e_one_steam','Q_c_two','Q_one_c_steam','Q_one_c_water'});
            writetable(Thheat,'heat_components_history.csv');
        end
        fprintf('已保存迭代历史到CSV文件\n');
    end
end

% =================== 收敛监视器初始化函数 ===================
function mon = init_convergence_monitor()
    % 初始化 H_down 和 m_all 的收敛监视器
    fig1 = figure('Name','Convergence Monitor (H_down & m_all)','Color','w','Position',[50 600 600 400]);
    
    % 创建子图布局
    tl = tiledlayout(fig1,2,3,'Padding','compact','TileSpacing','compact');
    
    % 子图1: H_down 迭代历史
    ax1 = nexttile(tl,1);
    mon.ln_H = animatedline(ax1,'Color','b','LineWidth',1.5);
    grid(ax1,'on');
    title(ax1,'H\_down history');
    xlabel(ax1,'Iter'); ylabel(ax1,'H\_down');
    
    % 子图2: H_down 误差
    ax2 = nexttile(tl,2);
    mon.ln_eH = animatedline(ax2,'Color','r','LineWidth',1.5);
    grid(ax2,'on');
    title(ax2,'|error\_H\_down|');
    xlabel(ax2,'Iter'); ylabel(ax2,'|error|');
    set(ax2,'YScale','log');
    
    % 子图3: m_all 迭代历史
    ax3 = nexttile(tl,3);
    mon.ln_m = animatedline(ax3,'Color','g','LineWidth',1.5);
    grid(ax3,'on');
    title(ax3,'m\_all history');
    xlabel(ax3,'Iter'); ylabel(ax3,'m\_all (kg/s)');
    
    % 子图4: m_all 误差
    ax4 = nexttile(tl,4);
    mon.ln_em = animatedline(ax4,'Color','m','LineWidth',1.5);
    grid(ax4,'on');
    title(ax4,'m\_all: |error| (|\Delta p|/tol\_dp)');
    xlabel(ax4,'Iter'); ylabel(ax4,'|error|');
    set(ax4,'YScale','log');
    
    % 子图5: 压降历史
    ax5 = nexttile(tl,5);
    mon.ln_dp = animatedline(ax5,'Color','k','LineWidth',1.5);
    grid(ax5,'on');
    title(ax5,'|\Delta p| history');
    xlabel(ax5,'Iter'); ylabel(ax5,'|\Delta p| (Pa)');
    set(ax5,'YScale','log');
    
    % 子图6: 充液率历史
    ax6 = nexttile(tl,6);
    mon.ln_fill = animatedline(ax6,'Color','c','LineWidth',1.5);
    grid(ax6,'on');
    title(ax6,'Filling rate history');
    xlabel(ax6,'Iter'); ylabel(ax6,'Filling rate (%)');
    
    drawnow;
end

function mon_tsat = init_Tsat_monitor()
    % 初始化 T_sat 收敛监视器
    fig2 = figure('Name','Convergence Monitor (T_sat)','Color','w','Position',[670 600 600 400]);
    
    % 创建子图布局
    tl = tiledlayout(fig2,2,2,'Padding','compact','TileSpacing','compact');
    
    % 子图1: T_sat 迭代历史
    ax1 = nexttile(tl,1);
    mon_tsat.ln_Tsat = animatedline(ax1,'Color','b','LineWidth',1.5);
    grid(ax1,'on');
    title(ax1,'T\_sat history');
    xlabel(ax1,'Iter'); ylabel(ax1,'T\_sat (K)');
    
    % 子图2: T_sat 误差
    ax2 = nexttile(tl,2);
    mon_tsat.ln_eTsat = animatedline(ax2,'Color','r','LineWidth',1.5);
    grid(ax2,'on');
    title(ax2,'|error\_T\_sat|');
    xlabel(ax2,'Iter'); ylabel(ax2,'|error|');
    set(ax2,'YScale','log');
    
    % 子图3: Q_e 和 Q_c 历史
    ax3 = nexttile(tl,3);
    mon_tsat.ln_Qe = animatedline(ax3,'Color','g','LineWidth',1.5);
    mon_tsat.ln_Qc = animatedline(ax3,'Color','m','LineWidth',1.5,'LineStyle','--');
    grid(ax3,'on');
    title(ax3,'Q\_e & Q\_c history');
    xlabel(ax3,'Iter'); ylabel(ax3,'Heat Transfer (W)');
    legend(ax3,{'Q_e','Q_c'},'Location','best');
    
    % 子图4: Q_e - Q_c 差值
    ax4 = nexttile(tl,4);
    mon_tsat.ln_dQ = animatedline(ax4,'Color','k','LineWidth',1.5);
    grid(ax4,'on');
    title(ax4,'Q\_e - Q\_c');
    xlabel(ax4,'Iter'); ylabel(ax4,'\Delta Q (W)');
    
    drawnow;
end

function mon_comp = init_components_monitor()
    % 初始化压降分量监视器，创建四个子图分别显示各组压降分量
    fig = figure('Name','Pressure Drop Components Monitor','Color','w','Position',[1290 600 600 400]);
    
    tl = tiledlayout(fig,2,2,'Padding','compact','TileSpacing','compact');
    
    % 子图1: 蒸发段入口及单相部分
    ax1 = nexttile(tl,1);
    mon_comp.ln_p_in_e = animatedline(ax1, 'Color', 'r', 'LineWidth',1, 'DisplayName','p\_in\_e');
    mon_comp.ln_p_one_e_water = animatedline(ax1, 'Color', 'g', 'LineWidth',1, 'DisplayName','p\_one\_e\_water');
    mon_comp.ln_p_one_e_steam = animatedline(ax1, 'Color', 'b', 'LineWidth',1, 'DisplayName','p\_one\_e\_steam');
    grid(ax1,'on');
    legend(ax1,'Location','best');
    title(ax1,'Evaporator: inlet & single-phase');
    xlabel(ax1,'Iter'); ylabel(ax1,'Pressure drop (Pa)');
    
    % 子图2: 蒸发段两相及重力部分
    ax2 = nexttile(tl,2);
    mon_comp.ln_p_two_e = animatedline(ax2, 'Color', 'r', 'LineWidth',1, 'DisplayName','p\_two\_e');
    mon_comp.ln_p_g_one_e = animatedline(ax2, 'Color', 'g', 'LineWidth',1, 'DisplayName','p\_g\_one\_e');
    mon_comp.ln_p_g_two_e = animatedline(ax2, 'Color', 'b', 'LineWidth',1, 'DisplayName','p\_g\_two\_e');
    mon_comp.ln_p_out_e = animatedline(ax2, 'Color', 'm', 'LineWidth',1, 'DisplayName','p\_out\_e');
    grid(ax2,'on');
    legend(ax2,'Location','best');
    title(ax2,'Evaporator: two-phase & gravity & outlet');
    xlabel(ax2,'Iter'); ylabel(ax2,'Pressure drop (Pa)');
    
    % 子图3: 上升段及冷凝段摩擦部分
    ax3 = nexttile(tl,3);
    mon_comp.ln_p_rise_f = animatedline(ax3, 'Color', 'r', 'LineWidth',1, 'DisplayName','p\_rise\_f');
    mon_comp.ln_p_rise_g = animatedline(ax3, 'Color', 'g', 'LineWidth',1, 'DisplayName','p\_rise\_g');
    mon_comp.ln_p_one_c_steam = animatedline(ax3, 'Color', 'b', 'LineWidth',1, 'DisplayName','p\_one\_c\_steam');
    mon_comp.ln_p_two_c = animatedline(ax3, 'Color', 'm', 'LineWidth',1, 'DisplayName','p\_two\_c');
    grid(ax3,'on');
    legend(ax3,'Location','best');
    title(ax3,'Riser & Condenser two-phase');
    xlabel(ax3,'Iter'); ylabel(ax3,'Pressure drop (Pa)');
    
    % 子图4: 冷凝段单相及进出口 + 下降段压降
    ax4 = nexttile(tl,4);
    mon_comp.ln_p_one_c = animatedline(ax4, 'Color', 'r', 'LineWidth',1, 'DisplayName','p\_one\_c');
    mon_comp.ln_p_out_c = animatedline(ax4, 'Color', 'g', 'LineWidth',1, 'DisplayName','p\_out\_c');
    mon_comp.ln_p_in_c = animatedline(ax4, 'Color', 'b', 'LineWidth',1, 'DisplayName','p\_in\_c');
    mon_comp.ln_p_down_f = animatedline(ax4, 'Color', 'c', 'LineWidth',1, 'DisplayName','p\_down\_f');
    mon_comp.ln_p_down_g = animatedline(ax4, 'Color', 'm', 'LineWidth',1, 'DisplayName','p\_down\_g');
    grid(ax4,'on');
    legend(ax4,'Location','best');
    title(ax4,'Condenser single-phase & Downcomer');
    xlabel(ax4,'Iter'); ylabel(ax4,'Pressure drop (Pa)');
    
    drawnow;
end

function mon_vol = init_volume_monitor()
    % 初始化体积量监视器
    fig = figure('Name','Volume Components Monitor','Color','w','Position',[50 100 600 400]);
    
    ax = axes(fig);
    mon_vol.ln_vol_e = animatedline(ax, 'Color', 'r', 'LineWidth',1.5, 'DisplayName','volume\_e\_1');
    mon_vol.ln_vol_r = animatedline(ax, 'Color', 'g', 'LineWidth',1.5, 'DisplayName','volume\_r\_1');
    mon_vol.ln_vol_c = animatedline(ax, 'Color', 'b', 'LineWidth',1.5, 'DisplayName','volume\_c\_1');
    mon_vol.ln_vol_d = animatedline(ax, 'Color', 'm', 'LineWidth',1.5, 'DisplayName','volume\_d\_1');
    grid(ax,'on');
    legend(ax,'Location','best');
    title(ax,'Volume components history');
    xlabel(ax,'Iter'); ylabel(ax,'Volume (m^3)');
    
    drawnow;
end

function mon_x = init_x_monitor()
    % 初始化干度监视器
    fig = figure('Name','Quality Monitor','Color','w','Position',[670 100 600 400]);
    
    ax = axes(fig);
    mon_x.ln_x = animatedline(ax, 'Color', 'k', 'LineWidth',1.5);
    grid(ax,'on');
    title(ax,'Quality x history');
    xlabel(ax,'Iter'); ylabel(ax,'x');
    
    drawnow;
end

function mon_extra = init_extra_monitor()
    % 初始化新增变量监视器（x1, rho_m, rho_m1, L_superheat_c, L_subcool_c, L_twophase_c, m_c_two）
    fig = figure('Name','Extra Variables Monitor','Color','w','Position',[1290 100 600 400]);
    
    tl = tiledlayout(fig,2,2,'Padding','compact','TileSpacing','compact');
    
    % 子图1: x1 和 m_c_two
    ax1 = nexttile(tl,1);
    yyaxis(ax1,'left');
    mon_extra.ln_x1 = animatedline(ax1, 'Color', 'r', 'LineWidth',1.5, 'DisplayName','x1');
    ylabel(ax1,'x1');
    yyaxis(ax1,'right');
    mon_extra.ln_m_c_two = animatedline(ax1, 'Color', 'b', 'LineWidth',1.5, 'DisplayName','m\_c\_two');
    ylabel(ax1,'m\_c\_two (kg)');
    grid(ax1,'on');
    title(ax1,'x1 & m\_c\_two');
    xlabel(ax1,'Iter');
    legend(ax1,'Location','best');
    
    % 子图2: rho_m 和 rho_m1
    ax2 = nexttile(tl,2);
    mon_extra.ln_rho_m = animatedline(ax2, 'Color', 'g', 'LineWidth',1.5, 'DisplayName','rho\_m');
    hold(ax2,'on');
    mon_extra.ln_rho_m1 = animatedline(ax2, 'Color', 'm', 'LineWidth',1.5, 'DisplayName','rho\_m1');
    grid(ax2,'on');
    title(ax2,'rho\_m & rho\_m1');
    xlabel(ax2,'Iter'); ylabel(ax2,'Density (kg/m^3)');
    legend(ax2,'Location','best');
    
    % 子图3: L_superheat_c, L_subcool_c, L_twophase_c
    ax3 = nexttile(tl,3);
    mon_extra.ln_L_superheat_c = animatedline(ax3, 'Color', 'b', 'LineWidth',1.5, 'DisplayName','L\_superheat\_c');
    hold(ax3,'on');
    mon_extra.ln_L_subcool_c = animatedline(ax3, 'Color', 'm', 'LineWidth',1.5, 'DisplayName','L\_subcool\_c');
    mon_extra.ln_L_twophase_c = animatedline(ax3, 'Color', 'c', 'LineWidth',1.5, 'DisplayName','L\_twophase\_c');
    grid(ax3,'on');
    title(ax3,'Condenser lengths');
    xlabel(ax3,'Iter'); ylabel(ax3,'Length (m)');
    legend(ax3,'Location','best');
    
    % 子图4: 留空
    ax4 = nexttile(tl,4);
    axis(ax4,'off');
    
    drawnow;
end

function mon_heat = init_heat_monitor()
    % 初始化热量分量监视器（Q_e_two, Q_e_one_steam, Q_c_two, Q_one_c_steam, Q_one_c_water）
    fig = figure('Name','Heat Transfer Components Monitor','Color','w','Position',[50 300 600 400]);
    
    tl = tiledlayout(fig,2,2,'Padding','compact','TileSpacing','compact');
    
    % 子图1: 蒸发段两相和过热
    ax1 = nexttile(tl,1);
    mon_heat.ln_Q_e_two = animatedline(ax1, 'Color', 'r', 'LineWidth',1.5, 'DisplayName','Q\_e\_two');
    hold(ax1,'on');
    mon_heat.ln_Q_e_one_steam = animatedline(ax1, 'Color', 'b', 'LineWidth',1.5, 'DisplayName','Q\_e\_one\_steam');
    grid(ax1,'on');
    title(ax1,'Evaporator: Q\_e\_two & Q\_e\_one\_steam');
    xlabel(ax1,'Iter'); ylabel(ax1,'Heat Transfer (W)');
    legend(ax1,'Location','best');
    
    % 子图2: 冷凝段两相
    ax2 = nexttile(tl,2);
    mon_heat.ln_Q_c_two = animatedline(ax2, 'Color', 'g', 'LineWidth',1.5, 'DisplayName','Q\_c\_two');
    grid(ax2,'on');
    title(ax2,'Condenser: Q\_c\_two');
    xlabel(ax2,'Iter'); ylabel(ax2,'Heat Transfer (W)');
    
    % 子图3: 冷凝段过热气
    ax3 = nexttile(tl,3);
    mon_heat.ln_Q_one_c_steam = animatedline(ax3, 'Color', 'm', 'LineWidth',1.5, 'DisplayName','Q\_one\_c\_steam');
    grid(ax3,'on');
    title(ax3,'Condenser: Q\_one\_c\_steam');
    xlabel(ax3,'Iter'); ylabel(ax3,'Heat Transfer (W)');
    
    % 子图4: 冷凝段过冷水
    ax4 = nexttile(tl,4);
    mon_heat.ln_Q_one_c_water = animatedline(ax4, 'Color', 'c', 'LineWidth',1.5, 'DisplayName','Q\_one\_c\_water');
    grid(ax4,'on');
    title(ax4,'Condenser: Q\_one\_c\_water');
    xlabel(ax4,'Iter'); ylabel(ax4,'Heat Transfer (W)');
    
    drawnow;
end