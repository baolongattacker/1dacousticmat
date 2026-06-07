function [invrho, invrhoz] = iso_acoustic1d_parameter(rho, dz)
%% 计算声波方程参数的辅助函数，用于预处理密度相关的参数
nz = length(rho);

invrhoz = zeros(nz,1);
invrho = 1 ./ rho;

C1 = 0.77793115; 
C2 = -0.17388691;
C3 = 0.02338713;

invdz = 1.0 / dz;

for iz = 7:nz - 6
    invrhoz(iz) = ( ...
        C1 * (invrho(iz+1) - invrho(iz-1)) + ...
        C2 * (invrho(iz+2) - invrho(iz-2)) + ...
        C3 * (invrho(iz+3) - invrho(iz-3)) ) * invdz;
end

end