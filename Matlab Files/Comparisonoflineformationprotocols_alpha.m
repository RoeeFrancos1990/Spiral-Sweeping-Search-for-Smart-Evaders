close all; clear all; clc;
VT= 1;
r=10;
R0 = (50:200);
n= 1;
deltaVVec = 5; 
ratio = zeros(1,length(n));
Vc_crit = zeros(1,length(n));


%Drift spiral Protocol%

VScriticalcirc=  (2*pi*R0*VT/r) + VT;
VS_deltaV = VScriticalcirc+ deltaVVec;
V_Copt=  (pi*R0*VT)/r;
VS = VS_deltaV;

expon = exp((2*pi*VT)./(sqrt((VS.^2)-(VT^2))));
N_spiral = ceil(((sqrt((VS.^2)-(VT^2)))./(2*pi*VT)).*log((r.*(2-expon))./((R0.*(1-expon))+(r.*(expon)))));
T_analytic_spiral = (-R0./VT) -((r.*expon)./(VT.*(1-expon)))+(((expon.^N_spiral).*R0)/VT)+...
    +(r*(expon.^(N_spiral+1))./(VT.*(1-expon)))+(r*N_spiral/VT);
R_N= (r./(expon-1))+(expon.^(N_spiral)).*(((R0.*(1-expon))+(r*expon))./(1-expon));
Rlast=r.*(expon-1);
R_down = (r+(Rlast/2)).*(VS./(VS+VT));
t_out= ((2*r)- R_N)./(VS+VT);
t_l = Rlast./VT;
tin_last=R_down./VS;

R_f = Rlast+(tin_last*VT);

t = R_f./(VS-VT);
t_tilde = (2*VS.*R_f)./((VS-VT).^2);
t_one = t + t_tilde;

V_end_game =  VT * (((2*r)+R_f)+ sqrt((8*r*R_f)+(R_f.^2)))./(2*(r-R_f));


T_spiral_1 = T_analytic_spiral + t_out + t_l + tin_last + t_one;



VScrit2 = VScriticalcirc; 
T_spiral_2 = zeros(1,length(VS));
for m=1:length(R0)
    VS = VScrit2(m)+ deltaVVec;
   
    R_i = R0(m);
    beta_i = asin((2*r*VS)./((VS+VT)*(R0(m) - (2*r))));
    T_spiral = [];
    T_in = [];
    betas_in= [];
    expon = exp((((2*pi./n(1))+beta_i)*VT)./sqrt((VS.^2)-(VT^2)));
    itr_counter = 0;
    while R_i > (2*r)
         itr_counter = itr_counter + 1;    
         betas_in = [betas_in,beta_i];
         T_spiral_i = ((R_i -r)*(expon-1))/VT;    
         T_spiral = [T_spiral,T_spiral_i];
         delta_i_eff = ((2*r) - ((R_i -r)*(expon-1)))*(VS/(VS+VT));
         T_in_i = delta_i_eff / VS;
         T_in = [T_in,T_in_i];
         R_i = R_i - delta_i_eff;
         curr_beta= beta_i;
         if R_i>4*r
             beta_i = asin((2*r*VS)./((VS+VT)*(R_i - (2*r))));
         elseif R_i<4*r && R_i>2*r
             beta_i = asin(((R_i-(2*r))*VS)./((VS+VT)*(R_i - (2*r))));
         end

         if (beta_i> (2*pi/n(1)))
             print('got here')
         end
         expon = exp((((2*pi./n(1))+beta_i)*VT)./sqrt((VS.^2)-(VT^2)));
    end

    T_e = R_i / VS;
    T_in = [T_in,T_e];
    spiraltimes = sum(T_spiral);
    inwardstimes = sum(T_in);

    total_no_end_game = spiraltimes + inwardstimes ;
    exponlast= exp((((2*pi./n(1)))*VT)./sqrt((VS.^2)-(VT^2)));
    T_l = r.*(exponlast-1) / VT;
    Rlast = T_l * VT;
    T_down = (r + (Rlast/2))./(VS+VT);
    Rf = (T_down*VT) + Rlast ;
    t = Rf./(VS-VT);
    t_tilde= (2*VS*Rf)./((VS-VT)^2);
    T_linear = t + t_tilde;
    T_end_game =  T_l + T_down +T_linear;
    T= total_no_end_game + T_end_game;
    V_end_game = ((2*r*VT) + (VT * Rf)) ./ ((2*r) -Rf);
    T_spiral_2(m) = T;
    
end




%circular Time calculation
Tone = zeros(1,length(deltaVVec));
Tcircular = zeros(1,length(deltaVVec));
Tin = zeros(1,length(deltaVVec));
T_circ = zeros(1,length(deltaVVec));

TlastplusTl = zeros(1,length(deltaVVec));



for i=1:length(R0)
DeltaV = deltaVVec;
VS = ((2*pi*R0(i)*VT) + (r*(DeltaV+VT)))./r;
N = ceil(log(((2*pi*r*VT)-(r.*(VS-VT)))./((2*pi*R0(i)*VT)-(r.*(VS-VT))))./(log(1+((2*pi*VT)./(VS+VT)))));
Tin(i) = (R0(i)./VS)+ ((1 +((2*pi*VT)./(VS+VT))).^(N-1)).*(((2.*pi.*R0(i).*VT)-(r.*(VS-VT)))./(VS.*(VS+VT)));
TlastplusTl(i) = ((2*pi*r)./VS) + (r./VS);
Rlast = TlastplusTl(i)*VT;
Tone(i) = (Rlast.*((3.*VS)-VT))./((VS-VT).^2);
Tcircular(i) = ((-R0(i).*(VS+VT))./(VT.*VS))+(((r*(VS-VT)).*(VS+VT+(2*pi.*VT.*N)))./(2.*pi.*VS.*(VT^2)))...
    +(((1+((2.*pi.*VT)./(VS+VT))).^(N)).*(((2*pi*R0(i).*VT)-(r.*(VS-VT)))./(VS.*VT)).*((VS+VT)./(2.*pi.*VT)))...
    + ((2*pi*r)./VS);
t = Rlast./(VS-VT);
t_tilde = (2.*VS.*Rlast)./((VS-VT).^2);
T_circ(i) = Tcircular(i)+ Tin(i) + Tone(i);
end




alpha = R0./r; 



figure(1)
plot(alpha,T_circ ,'LineWidth',2)
hold on
plot(alpha,T_spiral_1 ,'LineWidth',2)
hold on
plot(alpha,T_spiral_2 ,'LineWidth',2)
xlabel('$\frac{R_0}{r}$','Interpreter','latex');
ylabel('T');
hold on 
%title('T(R_0)','interpreter','latex')
legend('Circular','Drifting Spiral','Improved Spiral')
xlim([5,20])
matlab2tikz('comparison_spirals_circ_formation_protocols_time_alpha.tikz','width', '.9\textwidth')





