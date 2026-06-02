
clear;
clc;
close all;
tic;


color_library = [
    230, 111, 081;  
    038, 070, 083;  
    042, 157, 143   
] ./ 255;

Z = 100;
w = 0.2;
ZL = w*Z;
ZS = (1-w)*Z;
side = (ZL+1)*(ZS+1);
N = 6;
M=0;
p = 0.2;
q = 0.2;
r = 0.001;
mu = 1/Z;
kk = 10;
h = 0.2;
c = 0.18;
b1 = 2.5; b2 = 0.625;
c1 = c*b1; c2 = c*b2;
alpha1fuzhu =  linspace(0,0.8,100); alpha2fuzhu = 0.8;
gamma1 = 0.8; gamma2 = 0.8;
beta1 = 1; beta2 = 1; 
U1 = @(w) w^(1-gamma1)/(1-gamma1);
U2 = @(w) w^(1-gamma2)/(1-gamma2);

combMatrix = NaN(Z+1, Z+1);
for i = 0:Z
    for j = 0:min(i,N)
        combMatrix(i+1, j+1) = nchoosek(i, j);
    end
end


index_count = 0;
for i = 1:ZL+1
    for j = 1:ZS+1
        index_count = index_count + 1;
        xia_biao(index_count, :) = [i-1, j-1];
    end
end


a_s = zeros(side, 1);

for i = 1:side
    a_sg = 0;
    s_i_C1 = xia_biao(i, 1); 
    s_i_C2 = xia_biao(i, 2);

    for j = 0:N
        for k = 0:(N - j)
            for m = 0:(N - j - k)
                if j <= s_i_C1 && k <= (ZL - s_i_C1) && m <= s_i_C2 && (N - j - k - m) <= (ZS - s_i_C2)
                    if j * c1  + m * c2  >= (M * c* (ZL * b1 + ZS * b2) / (ZL + ZS))
                        term = combMatrix(s_i_C1 + 1, j + 1) ...
                            * combMatrix(ZL - s_i_C1 + 1, k + 1) ...
                            * combMatrix(s_i_C2 + 1, m + 1) ...
                            * combMatrix(ZS - s_i_C2 + 1, (N - j - k - m) + 1);
                        a_sg = a_sg + term;
                    end
                end
            end
        end
    end

    a_s(i, 1) = a_sg / combMatrix(Z + 1, N + 1); 
end


T_C1_D1 = @(ic1, ic2, fc1, fd1, fd2) (1 - mu) * (ic1 / Z) * ((ZL - ic1) / ((ZL - 1) + h*ZS)) * (1 / (1 + exp(kk * (fc1 - fd1)))) + (1 - mu) * (ic1 / Z) * ((h*(ZS-ic2)) / ((ZL - 1) + h*ZS)) * (1 / (1 + exp(kk * (fc1 - fd2)))) + mu * ic1 / Z;
T_D1_C1 = @(ic1, ic2, fd1, fc1, fc2) (1 - mu) * ((ZL-ic1) / Z) * (ic1 / ((ZL - 1) + h*ZS)) * (1 / (1 + exp(kk * (fd1 - fc1)))) + (1 - mu) * ((ZL-ic1) / Z) * ((h*ic2)) / ((ZL - 1) + h*ZS) * (1 / (1 + exp(kk * (fd1 - fc2)))) + mu * (ZL-ic1) / Z;
T_C2_D2 = @(ic1, ic2, fc2, fd2, fd1) (1 - mu) * (ic2 / Z) * ((ZS - ic2) / ((ZS - 1) + h*ZL)) * (1 / (1 + exp(kk * (fc2 - fd2)))) + (1 - mu) * (ic2 / Z) * ((h*(ZL-ic1)) / ((ZS - 1) + h*ZL)) * (1 / (1 + exp(kk * (fc2 - fd1)))) + mu * ic2 / Z;
T_D2_C2 = @(ic1, ic2, fd2, fc2, fc1) (1 - mu) * ((ZS - ic2) / Z) * (ic2 / ((ZS - 1) + h*ZL)) * (1 / (1 + exp(kk * (fd2 - fc2)))) + (1 - mu) * ((ZS - ic2) / Z) * ((h*ic1)) / ((ZS - 1) + h*ZL) * (1 / (1 + exp(kk * (fd2 - fc1)))) + mu * (ZS-ic2) / Z;


avg_C1 = zeros(length(alpha1fuzhu), length(alpha2fuzhu));
avg_C2 = zeros(length(alpha1fuzhu), length(alpha2fuzhu));

beta1_fuzhu_len = length(alpha1fuzhu);
beta2_fuzhu_len = length(alpha2fuzhu);

parfor bb1 = 1:beta1_fuzhu_len
    alpha1 = alpha1fuzhu(bb1);

    for bb2 = 1:beta2_fuzhu_len
        alpha2 = alpha2fuzhu(bb2);
        Pi_C1 = zeros(N + 1, N + 1);
        Pi_D1 = zeros(N + 1, N + 1);
        Pi_C2 = zeros(N + 1, N + 1);
        Pi_D2 = zeros(N + 1, N + 1);
        fc1g = (1-q+p-2*r)*U1(b1-beta1*c1)+(q-p+r)*U1(b1-beta1*c1+alpha1*b1)+r*U1((1-alpha1)*b1-beta1*c1);
        fc1ng = (1-q+p-2*r)*U1(b1-c1)+(q-p+r)*U1(b1-c1+alpha1*b1)+r*U1((1-alpha1)*b1-c1);
        fd1 = (1-p)*U1(b1)+p*U1((1-alpha1)*b1);
        fc2g = (1-q+p-2*r)*U2(b2-beta2*c2)+(q-p+r)*U2(b2-beta2*c2+alpha2*b2)+r*U2((1-alpha2)*b2-beta2*c2);
        fc2ng = (1-q+p-2*r)*U2(b2-c2)+(q-p+r)*U2(b2-c2+alpha2*b2)+r*U2((1-alpha2)*b2-c2);
        fd2 = (1-p)*U2(b2)+p*U2((1-alpha2)*b2);
        for KI = 0:N
            for T = 0: N-KI
                U = N-KI-T;

                if KI*c1+T*c2 >= M*c*(ZL*b1+ZS*b2)/(ZL+ZS)
                    Pi_C1(KI+1,T+1) = fc1g;
                else
                    Pi_C1(KI+1,T+1) = fc1ng;
                end

                Pi_D1(KI+1 ,T+1) = fd1;

                if KI*c1+T*c2 >= M*c*(ZL*b1+ZS*b2)/(ZL+ZS)
                    Pi_C2(KI+1,T+1) = fc2g;
                else
                    Pi_C2(KI+1,T+1) = fc2ng;
                end

                 Pi_D2(KI+1 ,T+1) = fd2;
            end
        end


        P_shift = zeros(side, side);

        select_gradient = zeros(side,2);
        for i=1:side

            ffc1 = fc1(xia_biao(i,1),xia_biao(i,2),ZL,ZS,Z,N,combMatrix,Pi_C1);
            ffc2 = fc2(xia_biao(i,1),xia_biao(i,2),ZL,ZS,Z,N,combMatrix,Pi_C2);
            ffd1 = fd1;
            ffd2 = fd2;
            shift_T_D2_C2 = T_D2_C2(xia_biao(i,1),xia_biao(i,2),ffd2,ffc2,ffc1);
            shift_T_C2_D2 = T_C2_D2(xia_biao(i,1),xia_biao(i,2),ffc2,ffd2,ffd1);
            shift_T_C1_D1 = T_C1_D1(xia_biao(i,1),xia_biao(i,2),ffc1,ffd1,ffd2);
            shift_T_D1_C1 = T_D1_C1(xia_biao(i,1),xia_biao(i,2),ffd1,ffc1,ffc2);
            if xia_biao(i,2)~=ZS
                P_shift(i,i+1) = shift_T_D2_C2;
            end
            if xia_biao(i,2)~=0
                P_shift(i,i-1) = shift_T_C2_D2;
            end
            if xia_biao(i,1)~=0
                P_shift(i,i-ZS-1) = shift_T_C1_D1;
            end
            if xia_biao(i,1)~=ZL
                P_shift(i,i+ZS+1) = shift_T_D1_C1;
            end
            select_gradient(i,1) = shift_T_D1_C1 - shift_T_C1_D1;
            select_gradient(i,2) = shift_T_D2_C2 - shift_T_C2_D2;
        end

        P_shift = P_shift + diag(1 - sum(P_shift, 2));

        P_shift = sparse(P_shift);
        [steady_distribution, ~] = eigs(P_shift', 1, 1-eps);
        steady_distribution = steady_distribution ./ sum(steady_distribution);


        avg_C1(bb1,bb2) = sum(xia_biao(:, 1) .* steady_distribution)/ZL;
        avg_C2(bb1,bb2) = sum(xia_biao(:, 2) .* steady_distribution)/ZS;
    end
end
toc



plot(alpha1fuzhu,avg_C1,'-.', 'LineWidth', 2, 'MarkerSize', 6, 'Color', color_library(3,:))
hold on
plot(alpha1fuzhu,avg_C2,'-.', 'LineWidth', 2, 'MarkerSize', 6, 'Color', color_library(1,:))
hold off
legend({'Average C1', 'Average C2'}, 'Interpreter', 'latex', 'Location', 'best');
xlim([0,0.8])
ylim([0,1])
set(gca, 'LineWidth', 1) 


