%% WORK CALCULUS
% Data loading
clc
clear all
close all
   
Kps=17e-6;  %[N/meter] stiffness obtained from particle scan.
totalexp=1;   %Total number of experiments in the folder
tmax=387500;
FXT=zeros(totalexp,tmax);
FYT=zeros(totalexp,tmax);

 
for jj=1:totalexp
   
    %%%%%%%%%% Iterative import data from the file %%%%%%%%%%%%%%%%
   nexp=num2str(jj);
   namefile=strcat('exp',nexp,'.txt');
    data=importdata(namefile);
    [fil,col]=size(data);
    M=fil;
 
Ntraps=1;
    K=Kps;
 
    t = data(:,2);
    dt=(max(t)-min(t))/length(t);
    k=1;
 
    for i =1:7:7*(Ntraps)
          t = data(:,i+1); % Time
         Fx(:,k)=(1e-12)*(data(1:tmax,i+2)-mean(data(1:tmax,i+2))); % Force in X with corrected off-set
         Fy(:,k)=(1e-12)*(data(1:tmax,i+3)-mean(data(1:tmax,i+3))); % Force in Y with corrected off-set
         P(:,k)=data(:,i+6);  % Power of the trap
         k=k+1;      
    end

    FXT(jj,:)=transpose(Fx);
    FYT(jj,:)=transpose(Fy);
    
 %   Mean power in mW (mili Watts)
    Pav=mean(P);
% % Clear variables
clear data Fx Fy Dx Dy P 
% close all
jj
end
%% Work calculus single

Kps=17e-6;%[N/meter] stiffness obtained from particle scan.
Kps=Kps;
WPx_ito=zeros(1,tmax);
WPy_ito=zeros(1,tmax);
kT=4.14E-21;

for i=1:totalexp
    for j=2:tmax
        %ITO
        WPx_ito(i,j)=FXT(i,j).*FXT(i,j)/Kps;
        WPy_ito(i,j)=FYT(i,j).*FYT(i,j)/Kps;
    end
end

WP_ito_instant=WPx_ito+WPy_ito;
WP_ito=cumsum(WP_ito_instant,2);
figure(2)
hold on 
plot(t(1:tmax),WP_ito/kT)
xlabel('t(s)')
ylabel('W(kbT)')
hold off

Wmean=WP_ito(:,tmax)/(kT*t(tmax));
Waverage=mean(WP_ito,1);
figure
hold on
plot(t(1:tmax),Waverage)
xlabel('t(s)')
ylabel('W(kbT)')
hold off

WP_ito=WP_ito';

Potencia=WP_ito(tmax)/t(tmax)
 
%% Work calculus

Kps=17e-6;%[N/meter] stiffness obtained from particle scan.
Kps=Kps;
WPx_ito=zeros(1,tmax);
WPy_ito=zeros(1,tmax);
kT=4.14E-21;

for i=1:totalexp
    for j=2:tmax
        %ITO
        WPx_ito(i,j)=FXT(i,j).*FXT(i,j)/Kps;
        WPy_ito(i,j)=FYT(i,j).*FYT(i,j)/Kps;
    end
end

WP_ito_instant=WPx_ito+WPy_ito;
WP_ito=cumsum(WP_ito_instant,2);
figure(2)
hold on 
plot(t(1:tmax),WP_ito(29,:)/kT)
xlabel('t(s)')
ylabel('W(kbT)')
hold off

Wmean=WP_ito(:,tmax)/(kT*t(tmax));
Waverage=mean(WP_ito,1);
figure
hold on
plot(t(1:tmax),Waverage)
xlabel('t(s)')
ylabel('W(kbT)')
hold off