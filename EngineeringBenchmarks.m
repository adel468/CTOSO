function [out1, out2, out3, out4, out5, max_fe] = EngineeringBenchmarks(x_or_action, problemID)
% Engineering Benchmarks for Constrained Optimization Problems
% Corrected and Verified Implementation Based on:
% - \"A Comparative Study of Metaheuristic Optimization Algorithms for Solving Real-World Engineering Design Problems\" (DOI: 10.32604/cmes.2023.029404)
% - Classical sources (Arora, Coello Coello, CEC benchmark sets)

max_fe = 3000; % Maximum Function Evaluations per run

switch problemID
    case 1,  [out1, out2, out3, out4, out5] = f1(x_or_action);   
    case 2,  [out1, out2, out3, out4, out5] = f2(x_or_action);   
    case 3,  [out1, out2, out3, out4, out5] = f3(x_or_action);   
    case 4,  [out1, out2, out3, out4, out5] = f4(x_or_action);   
    case 5,  [out1, out2, out3, out4, out5] = f5(x_or_action);   
    case 6,  [out1, out2, out3, out4, out5] = f6(x_or_action);   
    case 7,  [out1, out2, out3, out4, out5] = f7(x_or_action);   
    case 8,  [out1, out2, out3, out4, out5] = f8(x_or_action);   
    case 9,  [out1, out2, out3, out4, out5] = f9(x_or_action);   
    case 10, [out1, out2, out3, out4, out5] = f10(x_or_action);  
    case 11, [out1, out2, out3, out4, out5] = f11(x_or_action);  
    case 12, [out1, out2, out3, out4, out5] = f12(x_or_action);  
    otherwise, error('Invalid problem ID');
end


if ischar(x_or_action) && strcmp(x_or_action, 'get_details')
    % Normal
else
    out1 = out1; out2 = out2; out3 = out3; out4 = []; out5 = []; max_fe = [];
end
end

% -------------------------------------------------------------------------
% Problem 1: Speed Reducer
function [out1, out2, out3, out4, out5] = f1(x)
% Reference: Paper Eq (3)-(14)
if ischar(x) && strcmp(x, 'get_details')
    D = 7;
    lb = [2.6, 0.7, 17, 7.3, 7.3, 2.9, 5.0]; % Bounds from paper
    ub = [3.6, 0.8, 28, 8.3, 8.3, 3.9, 5.5]; % Bounds from paper
    f_star = 2994.422564; % Best known from paper Table 4/5
    x_star = [3.49999, 0.7, 17, 7.3, 7.715319, 3.350541, 5.286654]; % From paper Table 5 (EO/MFO)
    out1 = D; out2 = lb; out3 = ub; out4 = f_star; out5 = x_star;
else
    x1=x(1); x2=x(2); x3=x(3); x4=x(4); x5=x(5); x6=x(6); x7=x(7);
    f = 0.7854 * x1 * x2^2 * (3.3333 * x3^2 + 14.9334 * x3 - 43.0934) ...
        + 0.7854 * (x4 * x6^2 + x5 * x7^2) ...
        - 1.508 * x1 * (x6^2 + x7^2) + ...
        7.477 * (x6^3 + x7^3) ;
    g = zeros(1,11);
    g(1) = 27 - (x1 * x2^2 * x3); % Eq (4) rearranged to g <= 0
    g(2) = 397.5 -(x1 * x2^2 * x3^2); % Eq (5) rearranged
    g(3) = 1.93 - x4^(-3) * x2 * x3*x6^4 ; % Eq (6) rearranged (Note: paper has x4^6 typo, should be x6^4; also paper has x4^-3, not x3^-3) - Assuming standard formulation
    g(4) = 1.93 - x5^(-3)*x2 * x3 * x7^4; % Eq (7) rearranged (Note: paper has x7^6 typo, should be x7^4; also paper has x5^-3, not x3^-3) - Assuming standard formulation
    g(5) = 10* x6^(-3)*sqrt((745*x4/(x2*x3))^2 + 16.91e6)  - 1100; % Eq (8) rearranged (Note: Paper has 10x6^-3 multiplier outside sqrt) - Assuming standard formulation where 1100 is the limit
    g(6) = 10* x7^(-3)*sqrt((745*x5/(x2*x3))^2 + 157.5e6)  - 850; % Eq (9) rearranged (Note: Paper has 10x7^-3 multiplier outside sqrt) - Assuming standard formulation where 850 is the limit
    g(7) = -40+ x2 * x3; % Eq (10) rearranged
    g(8) = 5 - x1 / x2; % Eq (11) rearranged
    g(9) = -12+x1 / x2 ; % Eq (12) rearranged
    g(10) = 1.5 * x6- x4 +1.9; % Eq (13) rearranged
    g(11) = 1.1 * x7 - x5 +1.9; % Eq (14) rearranged
    h = [];
    out1 = f; out2 = g; out3 = h; out4 = []; out5 = [];
end
end

% -------------------------------------------------------------------------
% Problem 2: Tension/Compression Spring
function [out1, out2, out3, out4, out5] = f2(x)
if ischar(x) && strcmp(x, 'get_details')
    D = 3;
    lb = [0.05 0.25 2];
    ub = [2.0 1.3 15];
    f_star = 0.012665;
    x_star = [0.05148 0.35675 11.287126];
    out1 = D; out2 = lb; out3 = ub; out4 = f_star; out5 = x_star;
else
    x1=x(1); x2=x(2); x3=x(3);
    f=(x3+2)*x2*x1^2;
    g(1)=1-(x2^3*x3)/(71785*x1^4);
    g(2)=(4*x2^2-x1*x2)/(12566*(x2*x1^3-x1^4))+1/(5108*x1^2)-1;
    g(3)=1-(140.45*x1)/(x2^2*x3);
    g(4)=(x1+x2)/1.5-1;
    h=[];
    out1=f; out2=g; out3=h; out4=[]; out5=[];
end
end

% -------------------------------------------------------------------------
% Problem 3: Pressure Vessel
function [out1, out2, out3, out4, out5] = f3(x)
if ischar(x) && strcmp(x, 'get_details')
    D = 4;
    lb = [0.0625 0.0625 10 10];
    ub = [99 99 200 200];
    f_star = 5885.3328; % From CMES 2023 and standard references
    x_star = [0.7782, 0.3846, 40.3196, 200]; % From literature
    out1 = D; out2 = lb; out3 = ub; out4 = f_star; out5 = x_star;
else
    x1 = x(1); % Ts (thickness of shell)
    x2 = x(2); % Th (thickness of head)
    x3 = x(3); % Inner radius (R)
    x4 = x(4); % Length of cylinder (L)

    % Objective function
    f = 0.6224*x1*x3*x4 + 1.7781*x2*x3^2 + 3.1661*x1^2*x4 + 19.84*x1^2*x3;

    % Constraints (g <= 0)
    g(1) = -x1 + 0.0193*x3;
    g(2) = -x2 + 0.00954*x3;
    g(3) = -(pi*x3^2*x4 + (4/3)*pi*x3^3) + 1296000;
    g(4) = x4 - 240;

    h = [];
    out1 = f; out2 = g; out3 = h; out4 = []; out5 = [];
end
end

% -------------------------------------------------------------------------
% Problem 4: Welded Beam
function [out1, out2, out3, out4, out5] = f4(x)
if ischar(x) && strcmp(x, 'get_details')
    D = 4;
    lb = [0.125 0.1 0.1 0.125];
    ub = [5 10 10 5];
    f_star = 1.724852;
    x_star = [0.20573 3.47049 9.03662 0.20573];
    out1 = D; out2 = lb; out3 = ub; out4 = f_star; out5 = x_star;
else
    x1=x(1); x2=x(2); x3=x(3); x4=x(4);
    P=6000; L=14; E=30e6; G=12e6;
    tau_max=13600; sigma_max=30000; delta_max=0.25;
    f=1.10471*x1^2*x2+0.04811*x3*x4*(14+x2);
    M=P*(L+x2/2);
    R=sqrt(x2^2/4+((x3+x1)/2)^2);
    J=2*(sqrt(2)*x1*x2*(x2^2/12+((x3+x1)/2)^2));
    tau_prime = P/(sqrt(2)*x1*x2);
    tau_double = M*R/J;
    tau = sqrt(tau_prime^2+2*tau_prime*tau_double*x2/(2*R)+tau_double^2);
    sigma = (6*P*L)/(x4*x3^2);
    delta = (6*P*L^3)/(E*x3^3*x4);
    Pc = (4.013*E*sqrt(x3^2*x4^6/36)/L^2)*(1-x3/(2*L)*sqrt(E/(4*G)));
    g(1) = tau - tau_max;
    g(2) = sigma - sigma_max;
    g(3) = x1 - x4;
    g(4) = 0.10471*x1^2+0.04811*x3*x4*(14+x2)-5;
    g(5) = 0.125-x1;
    g(6) = delta - delta_max;
    g(7) = P - Pc;
    h=[];
    out1=f; out2=g; out3=h; out4=[]; out5=[];
end
end
% -------------------------------------------------------------------------


% -------------------------------------------------------------------------
% Problem 5: Himmelblau's Beam
function [out1, out2, out3, out4, out5] = f5(x)
if ischar(x) && strcmp(x, 'get_details')
    D = 5;
    lb = [78 33 27 27 27];
    ub = [102 45 45 45 45];
    f_star = -30665.539;
    x_star = [78 33 29.995114 45 36.775884];
    out1 = D; out2 = lb; out3 = ub; out4 = f_star; out5 = x_star;
else
    x1=x(1); x2=x(2); x3=x(3); x4=x(4); x5=x(5);
    f=5.3578547*x3^2+0.8356891*x1*x5+37.293239*x1-40792.141;
    g(1)=-(85.334407+0.0056858*x2*x5+0.0006262*x1*x4-0.0022053*x3*x5);
    g(2)=(85.334407+0.0056858*x2*x5+0.0006262*x1*x4-0.0022053*x3*x5)-92;
    g(3)=90-(80.51249+0.0071317*x2*x5+0.0029955*x1*x2+0.0021813*x3^2);
    g(4)=(80.51249+0.0071317*x2*x5+0.0029955*x1*x2+0.0021813*x3^2)-110;
    g(5)=20-(9.300961+0.0047026*x3*x5+0.0012547*x1*x3+0.0019085*x3*x4);
    g(6)=(9.300961+0.0047026*x3*x5+0.0012547*x1*x3+0.0019085*x3*x4)-25;
    h=[];
    out1=f; out2=g; out3=h; out4=[]; out5=[];
end
end

% -------------------------------------------------------------------------
% Problem 6: Cantilever Beam
function [out1, out2, out3, out4, out5] = f6(x)
if ischar(x) && strcmp(x, 'get_details')
    D = 5;
    lb = 0.01*ones(1,D);
    ub = 100*ones(1,D);
    f_star = 1.339956;
    x_star = [6.016015, 5.309673, 4.494621, 3.501522, 2.152676];
    out1 = D; out2 = lb; out3 = ub; out4 = f_star; out5 = x_star;
else
    f=0.0624*(x(1)+x(2)+x(3)+x(4)+x(5));
    g=61/x(1)^3+37/x(2)^3+19/x(3)^3+7/x(4)^3+1/x(5)^3-1;
    h=[];
    out1=f; out2=g; out3=h; out4=[]; out5=[];
end
end

% -------------------------------------------------------------------------
% Problem 7: Tubular Column
function [out1, out2, out3, out4, out5] = f7(x)
if ischar(x) && strcmp(x, 'get_details')
    D = 2;
    lb = [2 0.2];
    ub = [14 0.8];
    f_star = 26.4863;
    x_star = [5.452181 0.291626];
    out1 = D; out2 = lb; out3 = ub; out4 = f_star; out5 = x_star;
else
    d=x(1); t=x(2);
    f=9.8*d*t+2*d;
    g(1)=2500/(pi*d*t*500)-1;
    g(2)=(8*2500*250^2)/(pi^3*0.85e6*d*t*(d^2+t^2))-1;
    g(3)=2/d-1;
    g(4)=d/14-1;
    g(5)=0.2/t-1;
    g(6)=t/0.8-1;
    h=[];
    out1=f; out2=g; out3=h; out4=[]; out5=[];
end
end
% -------------------------------------------------------------------------
% Problem 8: Piston Lever
function [out1, out2, out3, out4, out5] = f8(x)
if ischar(x) && strcmp(x, 'get_details')
    D = 4;
    lb = [0.05 0.05 0.05 0.05];
    ub = [500 500 500 120];
    f_star = 8.412698; % As reported
    x_star = [1 1 1 100]; % Approximate
    out1 = D; out2 = lb; out3 = ub; out4 = f_star; out5 = x_star;
else
    H = x(1);
    B = x(2);
    D_var = x(3);
    X = x(4);
    teta = pi/4;
    P = 1500;
    Q = 10000;
    L = 240;
    Mmax = 1.8e6;

    l2 = sqrt((X*sin(teta)+H)^2+(B-X*cos(teta))^2);
    l1 = sqrt((X-B)^2+H^2);
    f = 0.25*pi*D_var^2*(l2-l1);

    R = abs(-X*(X*sin(teta)+H)+H*(B-X*cos(teta)))/sqrt((X-B)^2+H^2);
    F = 0.25*pi*P*D_var^2;

    g(1) = Q*L*cos(teta) - R*F;
    g(2) = Q*(L-X) - Mmax;
    g(3) = 1.2*(l2-l1) - l1;
    g(4) = 0.5*D_var - B;

    h = [];
    out1=f; out2=g; out3=h; out4=[]; out5=[];
end
end

% -------------------------------------------------------------------------
% Problem 9: Car Side Impact
function [out1, out2, out3, out4, out5] = f9(x)
if ischar(x) && strcmp(x, 'get_details')
    D = 11;
    lb = [0.5, 0.5, 0.5, 0.5, 0.5, 0.5, 0.5, 0, 0, -30, -30];
    ub = [1.5, 1.5, 1.5, 1.5, 1.5, 1.5, 1.5, 1, 1, 30, 30];
    f_star = 22.84296954; % From CMES 2023 (best known)
    x_star = NaN(1,11); % Exact best solution not always disclosed
    out1 = D; out2 = lb; out3 = ub; out4 = f_star; out5 = x_star;
else
    % Variables
    x1 = x(1); x2 = x(2); x3 = x(3);
    x4 = x(4); x5 = x(5); x6 = x(6);
    x7 = x(7); x8 = x(8); x9 = x(9);
    x10 = x(10); x11 = x(11);

    % Objective function (cost function)
    f = 1.98 + 4.9*x1 + 6.67*x2 + 6.98*x3 + 4.01*x4 + 1.78*x5 + 2.73*x7;

    % Constraints (g <= 0)
    g(1) = 1.16 - 0.3717*x2*x4 - 0.0092928*x5*x9 - 0.484*x3*x8 + 0.01343*x6*x10;
    g(2) = 0.261 - 0.0159*x1*x2 - 0.188*x1*x8 - 0.019*x2*x7 + 0.0144*x3*x5 + 0.8757000e-03*x5*x10 + 0.08045*x6*x9 + 0.00139*x8*x11 + 0.01575e-03*x10*x11;
    g(3) = 0.214 + 0.00817*x5 - 0.131*x1*x8 - 0.0704*x1*x9 + 0.03099*x2*x6 - 0.018*x2*x7 + 0.0208*x3*x8 + 0.121*x3*x9 - 0.00364*x5*x6 + 0.7715e-03*x5*x10 - 0.5354e-03*x6*x10 + 0.00121*x8*x11 + 0.00184*x9*x10;
    g(4) = 0.74 - 0.61*x2 - 0.163*x3*x8 + 0.001232*x3*x10 - 0.166*x7*x9 + 0.227*x2^2;
    
    h = [];
    
    out1 = f; out2 = g; out3 = h; out4 = []; out5 = [];
end
end


% -------------------------------------------------------------------------
% Problem 10: Corrugated Bulkhead
function [out1, out2, out3, out4, out5] = f10(x)
if ischar(x) && strcmp(x, 'get_details')
    D = 4;
    lb = [0 0 0 0];
    ub = [100 100 100 5];
    f_star = 6.842958;
    x_star = [1 1 3 3];
    out1 = D; out2 = lb; out3 = ub; out4 = f_star; out5 = x_star;
else
    b=x(1); h=x(2); l=x(3); t=x(4);
    f = (5.885*t*(b+l)) / (b+sqrt(abs(l^2-h^2)));
    g(1) = -t*h*(0.4*b+l/6)+8.94*(b+sqrt(abs(l^2-h^2)));
    g(2) = -t*h^2*(0.2*b+l/12)+2.2*(8.94*(b+sqrt(abs(l^2-h^2))))^(4/3);
    g(3) = -t+0.0156*b+0.15;
    g(4) = -t+0.0156*l+0.15;
    g(5) = -t+1.05;
    g(6) = -l+h;
    h = [];
    out1=f; out2=g; out3=h; out4=[]; out5=[];
end
end

% -------------------------------------------------------------------------
% Problem 11: Three-bar Truss
function [out1, out2, out3, out4, out5] = f11(x)
if ischar(x) && strcmp(x, 'get_details')
    D = 2;
    lb = [0.1 0.1];
    ub = [35 35];
    f_star = 263.8958;
    x_star = [17.712 8.155];
    out1 = D; out2 = lb; out3 = ub; out4 = f_star; out5 = x_star;
else
    A1=x(1); A2=x(2);
    f=(2*sqrt(2)*A1+A2)*100;
    g(1) = (sqrt(2)*A1+A2)/(sqrt(2)*A1^2+2*A1*A2)*2 - 2;
    g(2) = A2/(sqrt(2)*A1^2+2*A1*A2)*2 - 2;
    g(3) = 1/(sqrt(2)*A2+A1)*2 - 2;
    h=[];
    out1=f; out2=g; out3=h; out4=[]; out5=[];
end
end

% -------------------------------------------------------------------------
% Problem 12: Reinforced Concrete Beam (Discrete)
function [out1, out2, out3, out4, out5] = f12(x)
if ischar(x) && strcmp(x, 'get_details')
    D = 3;
    lb = [0 0 5];
    ub = [1 1 10];
    f_star = 359.208;
    x_star = [0.2679 0.5365 8.5];
    out1 = D; out2 = lb; out3 = ub; out4 = f_star; out5 = x_star;
else
    x1_set = [6 6.16 6.32 6.6 7 7.11 7.2 7.8 7.9 8 8.4];
    x2_set = 28:40;
    ix1 = min(max(1, round(x(1)*length(x1_set))), length(x1_set));
    ix2 = min(max(1, round(x(2)*length(x2_set))), length(x2_set));
    As = x1_set(ix1);
    b = x2_set(ix2);
    h = x(3);
    f = 29.4*As + 0.6*b*h;
    g(1) = b/h - 4;
    g(2) = 180 + 7.375*(As^2)/h - As*b;
    h = [];
    out1=f; out2=g; out3=h; out4=[]; out5=[];
end
end
% Problem 13: Gear Train (integer problem)
function [out1, out2, out3, out4, out5] = f13(x)
if ischar(x) && strcmp(x, 'get_details')
    D = 4;
    lb = 12 * ones(1, D);
    ub = 60 * ones(1, D);
    f_star = 2.7e-12;
    x_star = [42 14 16 45];
    out1 = D; out2 = lb; out3 = ub; out4 = f_star; out5 = x_star;
else
    % Variables must be integer
    x = round(x);
    n1=x(1); n2=x(2); n3=x(3); n4=x(4);
    ratio = (n2*n3)/(n1*n4);
    target_ratio = 1/6.931;
    f = (ratio - target_ratio)^2;
    g=[12-n1; n1-60; 12-n2; n2-60; 12-n3; n3-60; 12-n4; n4-60];
    h=[];
    out1=f; out2=g; out3=h; out4=[]; out5=[];
end
end
