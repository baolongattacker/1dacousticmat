function [seis] = iso_acoustic1d_propagation(K,rho,dz,dt,nlayer,src,sz,gz)
%% 一维各向同性声波传播模拟程序
% K：体积模量（Bulk modulus）向量，长度 = nz
% rho：密度向量，长度 = nz
% dz：空间步长
% dt：时间步长
% nlayer：边界层数（用于吸收边界条件）
% src：震源时间序列，长度 = nt
% sz：震源位置（网格索引）
% gz：接收器位置（网格索引）
%%
C1 = 0.77793115; 
C2 = -0.17388691;
C3 = 0.02338713;
D0 = -2.8215452; 
D1 = 1.57663238;
D2 = -0.18347238;
D3 = 0.01761260;

nz = length(K);
nt = length(src);
NZ = nz+2*nlayer;
sz = sz+nlayer;
gz = gz+nlayer;

K = [ones(nlayer,1)*K(1);K;ones(nlayer,1)*K(nz)];
rho = [ones(nlayer,1)*rho(1);rho;ones(nlayer,1)*rho(nz)];

vp = sqrt(K./rho);
D = eal1d(vp,nlayer,dz);
coef1 = (2.0-dt*dt.*(D.^2))./(1.0+dt.*D);
coef2 = -1.0*(1.0-dt.*D)./(1.0+dt.*D);
coef3 = dt*dt./(1.0+dt.*D);

[invrho, invrhoz] = iso_acoustic1d_parameter(rho, dz);
%%
p2 = zeros(NZ,1);
p1 = zeros(NZ,1);
p0 = zeros(NZ,1);
seis = zeros(nt,1);
%%
invdz = 1/dz;
% 表示介质的可压缩性倾向，在声波方程中作为权重系数。
invdzdz = 1/dz/dz;
% 表示密度倒数的空间变化率，反映介质非均匀性对波传播的影响。在非均匀介质中，当波从高密度区域传播到低密度区域时，这个导数项会影响波的反射和透射。
for it = 1:nt
    for iz = 4:NZ-3

        dpdz = (C1 * (p1(iz+1) - p1(iz-1)) ...
              + C2 * (p1(iz+2) - p1(iz-2)) + ...
                C3 * (p1(iz+3) - p1(iz-3))) * invdz;

        dpdzdz = (D0 * p1(iz) + ...
                  D1 * (p1(iz+1) + p1(iz-1)) + ...
                  D2 * (p1(iz+2) + p1(iz-2)) + ...
                  D3 * (p1(iz+3) + p1(iz-3))) * invdzdz;
 
         p2(iz) = coef1(iz) * p1(iz) + coef2(iz) * p0(iz) + coef3(iz) * ...
                    K(iz) * (invrhoz(iz) * dpdz + invrho(iz) * dpdzdz);
    end
    p2(sz) = p2(sz)+src(it);
    p0 = p1;
    p1 = p2;
    seis(it) = p2(gz);
end
end

