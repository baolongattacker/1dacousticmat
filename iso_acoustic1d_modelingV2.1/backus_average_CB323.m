clc ;clear ;close all
%% 参数设置
rawdata = load("F:\Project\基于随钻测井数据的高精度井震标定及速度建模\code\third_data\result\CB323_rawDATA.txt") ;
depth_rhob = rawdata(:,1);
density= rawdata(:, 3); 
[depth_rhob, iu] = unique(depth_rhob,'stable'); % 去重，并返回索引
density = density(iu);

depth_ac = rawdata(:,1);
ac = rawdata(:,2);
[depth_ac, iu] = unique(depth_ac,'stable');
ac = ac(iu);
% velocity = 1./ac(iu)*1000000;    
dz = 0.1 ;
dt = 0.001 ;
velocity = 0.3048 ./ (ac(iu) * 1e-6); 
% 雷克子波设置
f0   = 33;                   % Hz
wlen = 0.129;                 % 波子长度（ms），总时长
%% 生成零相位雷克子波（幅度归一到1）
t_max = wlen/2;
tw   = (-t_max:dt:t_max).';
pf   = pi*f0*tw;
w    = (1 - 2*pf.^2).*exp(-pf.^2);
wavelet    = w./max(abs(w));

%% 数据预处理
% 取重叠深度区间并建立均匀深度轴
zmin = max([min(depth_rhob), min(depth_ac)]);
zmax = min([max(depth_rhob), max(depth_ac)]);

z  = (zmin:dz:zmax).';

vp   = interp1(depth_ac,  velocity,  z, 'spline');
rho  = interp1(depth_rhob, density, z, 'spline');

% 简单填补，忽略NaN计算均值
bad = ~isfinite(vp) | ~isfinite(rho) | vp<=0 | rho<=0;
vp(bad)  = mean(vp, 'omitnan');   
rho(bad) = mean(rho, 'omitnan');

rho = rho * 1000;
% 1. 先计算柔量
invK = 1./(rho.*vp.^2);


% === 修改部分开始 ===
ns = 10;          % 粗化因子
Ls = 2*ns * dz;     % 平滑尺度（物理长度）

% % 3. 对密度进行算术平均平滑，对柔量(invK)进行算术平均平滑
% invK_s = smoothdata(invK, 'gaussian', round(Ls/dz));
% rho_s  = smoothdata(rho,  'gaussian', round(Ls/dz));

% 严格的 Backus 理论：
win = round(Ls/dz);
invK_s = movmean(invK, win);
rho_s  = movmean(rho,  win);

% 4. 将平滑后的柔量再反演回等效体积模量 K
K_s = 1 ./ invK_s; 
% === 修改部分结束 ===

% 5. 降采样抽取
K   = K_s(1:ns:end);
rho = rho_s(1:ns:end);

%%
save(".\well323backus.mat", 'K', 'rho');
% save("F:\Project\基于随钻测井数据的高精度井震标定及速度建模\code\third_data\data\CB805\well805_smooth.mat", 'Kc', 'rhoc');