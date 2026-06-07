function value=ricker(t,Vm)
%value=ricker(t,Vm) 
%this function is used to generate the ricker wavelet
%parameter:
%         t: time (unit: S)
%         Vm: peak frequency
%         value: return ricker wavelet value in the time of 't'
  value=(1-2*(pi*Vm*(t)).^2).*exp(-(pi*Vm*(t)).^2);