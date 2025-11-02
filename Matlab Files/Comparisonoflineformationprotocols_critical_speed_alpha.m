close all; clear all; clc;
VT= 1;
R0 = 100;
r = (5:0.1:20);
n= 1;
deltaVVec = 5; 
ratio = zeros(1,length(n));
Vc_crit_improved = zeros(1,length(n));


%Drift spiral Protocol%
VScriticalcirc=  (2*pi*R0*VT./r);
V_Copt=  (pi*R0*VT)./r;




beta_0 = asin((2*r)./(R0-2*r));
one = (((2*pi ./n)+beta_0).^2);
two = (log((R0+r)./(R0-r))).^2;
V_cprev= VT*sqrt((one./two)+1);


for k=1:length(r)
    VcSpiralConfinement = zeros(1,100);  
    VcSpiralConfinement(1) = V_Copt(k);  
    for j=2:100   
        currentVS= VcSpiralConfinement(j-1);
        nextVS = currentVS*1.01;
        counter =0;
        while (abs(nextVS-currentVS)>0.0001 &&counter<200)  
            currentVS = nextVS;
            curr_beta = asin((2*r(k)*currentVS)./((currentVS+VT).*(R0 - (2*r(k)))));
            expon = exp((((2*pi./n(1))+curr_beta)*VT)./sqrt((currentVS.^2)-(VT^2)));
            F_VS= ((2*r(k)*currentVS)./(currentVS+VT))-((R0-r(k)).*(expon -1));
            
          
            
            first = (2 * r(k) *(VT^2))./(((currentVS+VT).^2).*(sqrt((currentVS.^2)-(VT^2))).*(R0 - (2*r(k))).*(sqrt(1-(((2*r(k)*currentVS)./((currentVS+VT).*(R0 - (2*r(k))))).^2))));
            second = ((currentVS*VT).*((2*pi./n(1))+curr_beta))./(((currentVS.^2)-(VT^2)).^(1.5));
            F_Dot_VS = (2*r(k)*VT./((currentVS+VT).^2)) - ((R0 -r(k)).*expon).*(first - second);
            nextVS =  currentVS - F_VS./F_Dot_VS; 
            counter = counter +1;
        end
        VcSpiralConfinement(j) = nextVS;  
        counter =0;
    end
    Vc_crit_improved(k) = VcSpiralConfinement(100); 
    ratio(k) = Vc_crit_improved(k)/ V_Copt(k);
end


Vc_drifting = sqrt(((4*pi^2)./(log(R0./(R0-r)).^2))+1);





% figure(1)
% plot(R0,VScriticalcirc ,'LineWidth',2)
% hold on
% plot(R0,Vc_drifting ,'LineWidth',2)
% hold on
% plot(R0,Vc_crit_improved ,'LineWidth',2)
% hold on
% plot(R0,V_Copt ,'LineWidth',2)
% xlabel('R_0');
% ylabel('V_c');
% hold on 
% title('V_c (R_0)','interpreter','latex')
% legend('Circular','Drift Spiral','Imporoved Spiral','Optimal Minimal')
% xlim([50,250])
% matlab2tikz('comparison_spirals_circ_formation_protocols_crit_speeds_R0.tikz','width', '.9\textwidth')


alpha = R0./r; 

figure(2)
plot(alpha,VScriticalcirc ,'LineWidth',2)
hold on
plot(alpha,Vc_drifting ,'LineWidth',2)
hold on
plot(alpha,Vc_crit_improved ,'LineWidth',2)
hold on
plot(alpha,V_Copt ,'LineWidth',2)
%xlabel('r');
xlabel('$\frac{R_0}{r}$','Interpreter','latex');
ylabel('V_c');
hold on 
%title('V_c (r)','interpreter','latex')
legend('Circular','Drifting Spiral','Improved Spiral','Optimal Minimal')
xlim([5,20])
matlab2tikz('comparison_spirals_circ_formation_protocols_crit_speeds_alpha.tikz','width', '.9\textwidth')

