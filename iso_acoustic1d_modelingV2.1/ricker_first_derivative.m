function value = ricker_first_derivative(t, Vm)
% value = ricker_first_derivative(t, Vm) 
% 此函数用于生成雷克子波的一阶导数
% 参数：
%      t: 时间 (单位: 秒)
%      Vm: 峰值频率
%      value: 返回在时间't'处的雷克子波一阶导数值
value = -2 * (pi * Vm)^2 * t .* (3 - 2 * (pi * Vm * t).^2) .* exp(-(pi * Vm * t).^2);