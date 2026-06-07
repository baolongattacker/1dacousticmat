% clc,clear;close all;
%% 参数设置
rawdata = load("F:\Project\基于随钻测井数据的高精度井震标定及速度建模\code\third_data\result\CB803_rawDATA.txt") ;
depth_rhob = rawdata(:,1);
density= rawdata(:, 3); 
[depth_rhob, iu] = unique(depth_rhob,'stable'); % 去重，并返回索引
density = density(iu);
newTDRfid = readmatrix("F:\Project\基于随钻测井数据的高精度井震标定及速度建模\code\third_data\data\CB803\TDR1full\CB803lastfull.dat");
time_new_ms = newTDRfid(:,1);    % TIME, ms
tdr_zero = time_new_ms(1);
depth_ac = rawdata(:,1);
ac = rawdata(:,2);
[depth_ac, iu] = unique(depth_ac,'stable');
ac = ac(iu);
% velocity = 1./ac(iu)*1000000;    
dz = 0.125 ;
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
wavelet = w./max(abs(w));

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
invK = 1./(rho.*vp.^2);
% 在深度域平滑
% depth_smooth_win_m = 20*dz;
% if depth_smooth_win_m > 0
%     winN = max(1, round(depth_smooth_win_m/dz));
%     invK  = movmean(invK,  winN);
%     rho = movmean(rho, winN);
% end
block_mean_fill(invK, 10);
block_mean_fill(rho, 10);
K = 1./invK;
% K = resample(K, 1, 10);
% rho = resample(rho, 1, 10);
ns = 10;          % 粗化因子
Ls = ns * dz;     % 平滑尺度（物理长度）
K_s   = smoothdata(K,   'gaussian', round(Ls/dz));
rho_s = smoothdata(rho, 'gaussian', round(Ls/dz));
% 密度和体积模量是深度域的
K   = K_s(1:ns:end);
rho = rho_s(1:ns:end);

%%
save(".\well803_smooth.mat", 'K', 'rho');
% save("F:\Project\基于随钻测井数据的高精度井震标定及速度建模\code\third_data\data\CB805\well805_smooth.mat", 'Kc', 'rhoc');
%
nlayer = 500;
dt = 1e-4;
dz = 1.25;
sz = 1;
gz = 1;
f = 33;
t_delay = 1.5/f;
% t_delay = 0;
nz = length(rho); % 处理的平滑的合成地震记录的大小
% vp = sqrt(K ./ rho);
% Tmax = 2 * sum(dz ./ vp);   % 最大双程走时
% Ttotal = Tmax ;       % 加子波余量
% nt = ceil(Ttotal / dt);
nt = 15621;

%
z = (0:nz-1)*dz;
t = (0:nt-1)*dt;

%
src = ricker(t-t_delay,f);
src = gradient(src, dt);


% src = ricker_first_derivative(t-t_delay,f)
%
% load '.\well803_smooth.mat'
% load syn.mat
load well803.mat
load syn.mat
seis = read_matrix("F:\Project\基于随钻测井数据的高精度井震标定及速度建模\code\third_data\result\seismic\seismic_6001_1_CB803.bin",6001,1);
% wavelet=load("CB803_inverwave2325_301_33.txt");
% wavelet = [wavelet;zeros(1200,1)];
% wavelet = [wavelet(109:end);zeros(109,1)];
% wavelet=resample(wavelet,length(src),length(wavelet));
% plot(wavelet)
% hold on
% plot(src)
% src=wavelet;
% src = gradient(src, dt);

%% 背景场分离
sub_layer = 20;
% 前sub_layer层是真实值，随地层变化的，从第sub_layer层到最后，全部使用第sub_layer的值
K0 =  [K(1:sub_layer); repmat(K(sub_layer), nz - sub_layer, 1)];
rho0 = [rho(1:sub_layer); repmat(rho(sub_layer), nz - sub_layer, 1)];
%% 相减后得到的是仅由layer下面的层不均匀性所引起的反射响应。
syn_fm1 = iso_acoustic1d_propagation(K,rho,dz,dt,nlayer,src,sz,gz);
syn_fm0 = iso_acoustic1d_propagation(K0,rho0,dz,dt,nlayer,src,sz,gz);
syn_fm = syn_fm1 - syn_fm0;
%% 统一到相同长度
% length_t=1:length(syn);
% seis_well = seis(tdr_zero:tdr_zero+length(syn)-1);
length_t=1:1537;
seis_well = seis(tdr_zero:tdr_zero+1536);
syn_fm = resample(syn_fm,length(seis_well),length(syn_fm));
seis_visual = [repmat(syn(1:1537)./max(abs(syn(1:1537))),1,3),repmat(seis_well./max(abs(seis_well)),1,3),repmat(syn_fm./max(abs(syn_fm)),1,3)];
%% 分段显示
figure('Position', [100 100 300 900]);
xwigb(seis_visual(1:800,:), length_t(1:800), [1,2,3,5,6,7,9,10,11,12], 1.0, 1.5, 'vertical', 'peak_fill', 'k');
ylabel('Time (s)');
current_yticks = get(gca, 'YTick');
new_ylabel_values = current_yticks + tdr_zero;
new_labels = cell(length(new_ylabel_values), 1);
for i = 1:length(new_ylabel_values)
    new_labels{i} = sprintf('%d', round(new_ylabel_values(i)));
end
set(gca, 'YTickLabel', new_labels);
set(gca, 'FontSize', 20);
grid on;
info_str = sprintf('Ricker合成|井旁道|正演记录');
title(info_str, 'FontSize', 20);

figure('Position', [100 100 300 900]);
xwigb(seis_visual(801:end,:), length_t(801:end), [1,2,3,5,6,7,9,10,11,12], 1.0, 1.5, 'vertical', 'peak_fill', 'k');
ylabel('Time (s)');
current_yticks = get(gca, 'YTick');
new_ylabel_values = current_yticks + tdr_zero;
new_labels = cell(length(new_ylabel_values), 1);
for i = 1:length(new_ylabel_values)
    new_labels{i} = sprintf('%d', round(new_ylabel_values(i)));
end
set(gca, 'YTickLabel', new_labels);
set(gca, 'FontSize', 20);
grid on;
info_str = sprintf('Ricker合成|井旁道|正演记录');
title(info_str, 'FontSize', 20);

%% 整道显示
figure('Position', [200 200 300 900]);
xwigb(seis_visual, length_t, [1,2,3,5,6,7,9,10,11,12], 1.0, 1.5, 'vertical', 'peak_fill', 'k');
ylabel('Time (s)');
current_yticks = get(gca, 'YTick');
new_ylabel_values = current_yticks + tdr_zero;
new_labels = cell(length(new_ylabel_values), 1);
for i = 1:length(new_ylabel_values)
    new_labels{i} = sprintf('%d', round(new_ylabel_values(i)));
end
set(gca, 'YTickLabel', new_labels);
set(gca, 'FontSize', 20);
grid on;
info_str = sprintf('Ricker合成|井旁道|正演记录');
title(info_str, 'FontSize', 20);
%%
% 介质本构意义上的(纵波速度)声速
vp = sqrt(K./rho);
figure;
subplot(1,4,1);
plot(vp,z,'k','LineWidth',1.5);grid on;
xlim([500 7500]);ylim([0,max(z)]),
set(gca,'YDir','reverse')
xlabel('Velocity (m/s)'),ylabel('Depth (m)');
title('v_p');
set(gca, 'FontSize', 20);
subplot(1,4,2);
plot(rho,z,'k','LineWidth',1.5);grid on;
xlim([500 2800]);ylim([0,max(z)]),
set(gca,'YDir','reverse')
xlabel('density (kg/m^3)'),ylabel('Depth (m)');
title('\rho');
set(gca, 'FontSize', 20);

src = resample(src,length(seis_well),length(src));

subplot(1,4,3);
plot(src,length_t,'k','LineWidth',2);grid on;
xlabel('Amplitude'),ylabel('Time (s)');
ylim([0,max(length_t)]);
title('wavelet');
set(gca,'YDir','reverse');
set(gca, 'FontSize', 20);
subplot(1,4,4);
plot(syn_fm./max(abs(syn_fm)),length_t,'k','LineWidth',1.5);grid on;
% hold on 
% plot(0.9*seis_well./max(abs(seis_well)),t,'r','LineWidth',1);grid on;
% hold on
% plot(seis1,t,'b-','LineWidth',1);grid on;
xlabel('Amplitude'),ylabel('Time (s)');
% legend("modeling","VSP");
ylim([0,max(length_t)]);
title('seismogram');
set(gca,'YDir','reverse')
current_yticks = get(gca, 'YTick');
new_ylabel_values = current_yticks + 1464;
% 创建新标签
new_labels = cell(length(new_ylabel_values), 1);
for i = 1:length(new_ylabel_values)
    new_labels{i} = sprintf('%d', round(new_ylabel_values(i)));
end

% 应用新标签
set(gca, 'YTickLabel', new_labels);
set(gca, 'FontSize', 20);
print(gcf,'-dpng','-r300','results3.png');

