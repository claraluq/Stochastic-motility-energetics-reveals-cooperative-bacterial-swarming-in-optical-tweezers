%% MSD CALCULUS
clear all
close all
clc

% LOAD FORCES
namefile=strcat('cluster5_65fps.txt');
data=load(namefile);
Fx=(data(:,3)-mean(data(:,3))); % Force in X with corrected off-set
Fy=(data(:,4)-mean(data(:,4))); % Force in Y with corrected off-set
t=data(:,2);
jin=1;
index=0;
for i=2:length(data)
    if data(i,1)~=data(i-1,1)
        joff=i;
        index=index+1;
        tsub(index)=data(round((joff-jin)/2)+jin,2);
        Fsub(index)=Fx(joff);
        frames(index)=joff;
        jin=joff;
    end
end

% % LOAD POSITIONS
pos=load('exp1_dead_CM_2.dat');
res=95.9E-9; %m/px

% % % DISPLACEMENTS
dx=diff(pos(:,1)*res);
dy=diff(pos(:,2)*res);

% % INTERPOLATE DISPLACEMENTS
% dintx=spline(tsub(1:length(dx)),dx,t)*res; 
% dinty=spline(tsub(1:length(dy)),dy,t)*res;
% 
% tend=find(t==tsub(length(pos)));


%% Autocorrelation definition

N=length(dx);
R_x = zeros(1, 2*N-1);
R_y= zeros(1, 2*N-1);
for k = -N+1:N-1
    for n = 1:N
        if (n + k > 0) && (n + k <= N)
            R_x(k + N)=R_x(k + N)+dx(n)*dx(n + k);
            R_y(k + N)=R_y(k + N)+dy(n)*dy(n + k);
        end
    end
end

% lags vector
lagsx=-N+1:N-1;
R_x = R_x / R_x(N);
R_y = R_y / R_y(N);
figure
hold on
plot(lagsx,R_x)
plot(lagsx,R_y)
% xlim([0 1500])
xlabel('Lag time (\tau(s))');
ylabel('C');
legend('C(x)','C(y)')
set(gca, 'XScale', 'log')
title('Autocorrelation displacements');
grid on;
hold off


%% Autocorrelation for forces
Nf=length(Fx(1:80000));
R_fx = zeros(1, 2*Nf-1);
vfx=var(Fx(1:80000));
vfy=var(Fy(1:80000));

for k = -Nf+1:Nf-1
    for n = 1:Nf
        if (n + k > 0) && (n + k <= Nf)
            R_fx(k + Nf)=R_fx(k + Nf)+Fx(n)*Fx(n + k);
        end
    end
end

% lags vector
lags=(-Nf+1:Nf-1)*t(2);

R_fy = zeros(1, 2*Nf-1);

for k = -Nf+1:Nf-1
    for n = 1:Nf
        if (n + k > 0) && (n + k <= Nf)
            R_fy(k + Nf)=R_fy(k + Nf)+Fy(n)*Fy(n + k);
        end
    end
end

% R_fx = R_fx / R_fx(Nf);
% R_fy = R_fy / R_fy(Nf);

R_fx = R_fx / max(R_fx);
R_fy = R_fy / max(R_fy);

figure
hold on
plot(lags,R_fx)
% plot(lags,R_fy)
xlabel('Lag time (\tau (s))');
ylabel('C');
% legend('C(Fx)','C(Fy)')
set(gca, 'XScale', 'log')
% set(gca, 'YScale', 'log')
title('Autocorrelation');
grid on;
hold off

%% MSD definition

MSD_fx=zeros(1, Nf-1);
MSD_fy=zeros(1, Nf-1);
% MSD forces
for k = 1:Nf-1
    sumfx = 0;
    sumfy = 0;
    for n = 1:Nf-k
        sumfx = sumfx + (Fx(n+k) - Fx(n))^2;
        sumfy = sumfy + (Fy(n+k) - Fy(n))^2;
    end
    MSD_fx(k) = sumfx / (Nf-k);
    MSD_fy(k) = sumfy / (Nf-k);
end
lags_msd_f = (1:Nf-1)*t(2);

figure
hold on
plot(lags_msd_f, MSD_fx, '-');
plot(lags_msd_f, MSD_fy, '-');
set(gca, 'XScale', 'log')
set(gca, 'YScale', 'log')
xlabel('Lags (\tau(s))');
ylabel('MSD');
legend('MSD(Fx)','MSD(Fy)')
title('MSD forces');
grid on;
hold off
%%
MSD_x=zeros(1, N-1);
MSD_y=zeros(1, N-1);
% MSD displacements
for k = 1:N-1
    sumx = 0;
    sumy = 0;
    for n = 1:N-k
        sumx = sumx + (dx(n+k) - dx(n))^2;
        sumy = sumy + (dy(n+k) - dy(n))^2;
    end
    MSD_x(k) = sumx/ (N-k);
    MSD_y(k) = sumx/ (N-k);
end
lags_msd_x = (1:N-1)*tsub(2);
figure
hold on
% Graficar el MSD
loglog(lags_msd_x, MSD_x, '-');
loglog(lags_msd_x, MSD_y, '-');
set(gca, 'XScale', 'log')
set(gca, 'YScale', 'log')
xlabel('Lags (\tau(s))');
ylabel('MSD');
legend('MSD(x)','MSD(y)')
title('MSD displacements');
grid on;
hold off
 save('cluster_alive_msd','MSD_y','MSD_x','lags_msd_x')