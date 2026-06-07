function [D] = eal1d(vp,nlayer,dz)

NZ=length(vp);
nz=NZ-2*nlayer;
vp_top = vp(nlayer+1);
vp_bottom = vp(nlayer+nz);
Lz = nlayer*dz;
R = 10^(-(log10(nlayer)-1)/log10(2)-3);
d0_top = -log(R)*(3*vp_top)/(2*Lz);
d0_bottom = -log(R)*(3*vp_bottom)/(2*Lz);
D = zeros(NZ,1);
for i = 1:nlayer
    D(i) = d0_top*((nlayer-i)/nlayer)^2;
    D(NZ-i+1) = d0_bottom*((nlayer-i)/nlayer)^2;
end

end

