clc,clear;close all;
%% 读取数据
% load 'well803_smooth.mat'
load well323backus.mat
% load syn.mat
% load well803.mat
load syn323.mat
nlayer = 500;
dz = 1;% 模型粗化，从测井的0.125m到1.25m
% dt = 1e-4;
% 计算dt
% 2. 从平滑粗化后的速度模型中找出最大速度
vp = sqrt(K ./ rho);
V_max = max(vp);
% 3. 设定安全系数（柯朗数），通常取 0.5 左右即可
Courant_Number = 0.5;
% 4. 自动计算出安全的时间步长 dt
dt_safe = Courant_Number * (dz / V_max);
dt = dt_safe ;
sz = 1;
gz = 1;
f = 33;
t_delay = 1.5/f;
wlen = 0.201 ;
% t_delay = 0;
nz = length(rho); % 处理的平滑的合成地震记录的大小
% --- 自动计算时间网格点数 nt ---
vp = sqrt(K ./ rho); % 计算当前粗化模型中每一层的等效纵波速度 (m/s)
Tmax = 2 * sum(dz ./ vp);   
% 核心物理量2：总模拟物理时长 (s)
% 必须加上子波总长度(wlen)和震源激发延迟(t_delay)，否则最底层界面的反射尾波会被强行腰斩
Ttotal = Tmax + wlen + t_delay;       

% 计算所需的离散时间网格点数 (向上取整保证覆盖总时间)
nt = ceil(Ttotal / dt);
% nt = 15621;

%
z = (0:nz-1)*dz;
t = (0:nt-1)*dt;

%
% src = ricker(t-t_delay,f);


src = ricker_first_derivative(t-t_delay,f);
%

seis = read_matrix("F:\Project\基于随钻测井数据的高精度井震标定及速度建模\code\third_data\result\seismic\seismic_6001_1_CB323.bin",6001,1);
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
% t=1:1538;
% length_t=1:length(syn);
% seis_well = seis(tdr_zero:tdr_zero+length(syn)-1);
newTDRfid = readmatrix("F:\Project\基于随钻测井数据的高精度井震标定及速度建模\code\third_data\data\CB323\cb323VaryFrequence\CB323_newTDR40hz.dat");
time_new_ms = newTDRfid(:,1);    % ms
tdr_zero = time_new_ms(1);
seis_well = seis(tdr_zero:3001);
target_len = length(seis_well) ;
dt_target = 0.001 ;
t_target = (0:target_len-1)' * dt_target ;
% syn_fm = resample(syn_fm,length(seis_well),length(syn_fm));
% syn = resample(syn,length(seis_well),length(syn));
% seis_visual = [repmat(syn./max(abs(syn)),1,3),repmat(seis_well./max(abs(seis_well)),1,3),repmat(syn_fm./max(abs(syn_fm)),1,3)];
% 2. 提取正演模拟出来的“真实物理时间轴” (步长为 dt，例如 1e-4)
t_syn = (0:nt-1)' * dt;
% 3. 基于物理时间进行一维插值重采样！
% 使用 'spline' 保持波形平滑，使用 0 作为外推值(如果正演时间短于实际地震道，后面补零)
% syn_fm_aligned = interp1(t_syn - t_delay, syn_fm, t_target, 'spline', 0);
syn_fm_aligned = interp1(t_syn, syn_fm, t_target, 'spline', 0);

dt_syn_conv = 0.001; % 1ms
len_syn = length(syn);

% 为 syn 生成它自己真实的 1ms 物理时间轴
% 假设 syn 的第一个点对应标定窗口的起点 (相对时间 0)
t_syn_conv = (0 : len_syn - 1)' * dt_syn_conv;
syn_aligned = interp1(t_syn_conv, syn, t_target, 'spline', 0);

% 4. 用于画图的时间轴(点数)
length_t = (1:target_len)';

% 将物理对齐后的数据拼接用于显示
seis_visual = [repmat(syn_aligned./max(abs(syn_aligned)),1,3), ...
               repmat(seis_well./max(abs(seis_well)),1,3), ...
               repmat(syn_fm_aligned./max(abs(syn_fm_aligned)),1,3)];
%% 分段显示
figure('Position', [100 100 300 900]);
xwigb(seis_visual(1:1200,:), length_t(1:1200), [1,2,3,5,6,7,9,10,11], 1.0, 1.5, 'vertical', 'peak_fill', 'k');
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
xwigb(seis_visual(1201:end,:), length_t(1201:end), [1,2,3,5,6,7,9,10,11,12], 1.0, 1.5, 'vertical', 'peak_fill', 'k');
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
%% 展示正演数据
% % 介质本构意义上的(纵波速度)声速
% vp = sqrt(K./rho);
% %% 1. 计算粗化后的反射系数 (深度域)
% Z = rho .* vp; 
% R_depth = diff(Z) ./ (Z(1:end-1) + Z(2:end)); 
% z_mid = z(1:end-1); % 反射界面所在的深度点
% 
% % 计算双程走时 (TWT)，注意 dz 是粗化后的 1.25m
% dt_depth = 2 * dz ./ vp; 
% t_cum = cumsum(dt_depth); % 每个深度点对应的相对时间
% t_R_raw = t_cum(1:end-1); % 反射界面对应的时间点
% 
% dt_target = 0.001; % 1ms 采样率
% t_1ms = (0 : dt_target : max(t_R_raw))';
% % 使用 nearest 插值或直接归位，保留“脉冲”特征
% R_1ms = interp1(t_R_raw, R_depth, t_1ms, 'linear', 0);
% t_plot = t_1ms * 1000 + tdr_zero;
% 
% figure;
% subplot(1,5,1);
% plot(vp,z,'k','LineWidth',1.0);grid on;
% xlim([500 7500]);ylim([0,max(z)]),
% set(gca,'YDir','reverse')
% xlabel('Velocity (m/s)'),ylabel('Depth (m)');
% title('v_p');
% set(gca, 'FontSize', 20);
% 
% subplot(1,5,2); 
% plot(rho,z,'k','LineWidth',1.0);grid on;
% xlim([500 2800]);ylim([0,max(z)]),
% set(gca,'YDir','reverse')
% xlabel('density (kg/m^3)'),ylabel('Depth (m)');
% title('\rho');
% set(gca, 'FontSize', 20);
% src = resample(src,length(seis_well),length(src));
% 
% subplot(1,5,3);
% h = stem(t_plot, R_1ms, 'Color', [0.2 0.2 0.2], 'Marker', 'none', 'LineWidth', 1);
% view(90, 90); % 旋转坐标轴，使时间轴垂直向下
% % 关键修正 1：反转 X 轴（时间轴），使其从上往下增加
% set(gca, 'XDir', 'reverse', 'FontSize', 12); 
% xlabel('Time (s)'); % 虽然叫 xlabel，但旋转后它显示在纵轴上
% ylabel('R');        % 虽然叫 ylabel，但旋转后它显示在横轴上
% xlim([min(t_plot), max(t_plot)]);
% ylim([-0.2, 0.2]); 
% grid on;
% title('R');
% set(gca, 'FontSize', 20);
% 
% subplot(1,5,4);
% plot(src,length_t,'k','LineWidth',2);grid on;
% xlabel('Amplitude'),ylabel('Time (s)');
% ylim([0,max(length_t)]);
% title('wavelet');
% set(gca,'YDir','reverse');
% set(gca, 'FontSize', 20);
% 
% subplot(1,5,5);
% plot(syn_fm./max(abs(syn_fm)),length_t,'k','LineWidth',1.5);grid on;
% % hold on 
% % plot(0.9*seis_well./max(abs(seis_well)),t,'r','LineWidth',1);grid on;
% % hold on
% % plot(seis1,t,'b-','LineWidth',1);grid on;
% xlabel('Amplitude'),ylabel('Time (s)');
% % legend("modeling","VSP");
% ylim([0,max(length_t)]);
% title('seismogram');
% set(gca,'YDir','reverse')
% current_yticks = get(gca, 'YTick');
% new_ylabel_values = current_yticks + 1464;
% % 创建新标签
% new_labels = cell(length(new_ylabel_values), 1);
% for i = 1:length(new_ylabel_values)
%     new_labels{i} = sprintf('%d', round(new_ylabel_values(i)));
% end
% 
% % 应用新标签
% set(gca, 'YTickLabel', new_labels);
% set(gca, 'FontSize', 20);
% print(gcf,'-dpng','-r300','results3.png');
