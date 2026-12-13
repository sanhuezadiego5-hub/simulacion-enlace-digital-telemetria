% Enlace digital AWGN reproducible. MATLAB R2025b, sin toolboxes adicionales.
% Ejecutar: cd a esta carpeta; simulacion_enlace
clear; close all; clc;
root=fileparts(mfilename('fullpath')); cd(root);
if ~exist('figuras','dir'), mkdir figuras; end
rng(20261130,'twister'); set(groot,'defaultFigureVisible','off');
set(groot,'defaultAxesFontSize',11); set(groot,'defaultLineLineWidth',1.5);
names={'BPSK','QPSK','16QAM'}; ks=[1 2 4];
snrGrid={ [0 2 4 6 8 10 10.4 10.6 11 12], [0 2 4 6 8 10 10.4 10.6 11 12], [0 2 4 6 8 10 12 14 14.3 14.5 15 16] };
rows=[]; tic;
for m=1:3
 k=ks(m);
 % Prueba exhaustiva del mapeo sin ruido.
 allb=dec2bin(0:2^k-1,k)-'0'; assert(isequal(demap(map(allb,m),m),allb));
 for db=snrGrid{m}
  if (m<3 && db>=10)||(m==3 && db>=14), N=30000000; else, N=2000000; end
  e=0; n=0; gamma=10^(db/10); sigma=sqrt(1/(2*k*gamma));
  while n<N
   ns=min(100000,(N-n)/k); b=randi([0 1],ns,k);
   s=map(b,m); r=s+sigma*(randn(ns,1)+1i*randn(ns,1));
   bh=demap(r,m); e=e+nnz(b~=bh); n=n+ns*k;
  end
  p=e/n; z=1.95996398454; c=(p+z*z/(2*n))/(1+z*z/n);
  h=z*sqrt(p*(1-p)/n+z*z/(4*n*n))/(1+z*z/n);
  lo=max(0,c-h); hi=c+h; if e==0, hi=1-0.05^(1/n); end
  rows=[rows; m db n e p theory(db,m) lo hi]; %#ok<AGROW>
  fprintf('%s %4.1f dB N=%d errores=%d BER=%.4g IC=[%.4g, %.4g]\n',names{m},db,n,e,p,lo,hi);
 end
end
T=array2table(rows,'VariableNames',{'modulacion','EbN0_dB','bits','errores','BER','teoria','IC95_inf','IC95_sup'});
writetable(T,'resultados_ber.csv');
threshold=arrayfun(@(m) fzero(@(d) log10(theory(d,m))+6,[5 20]),1:3);
writetable(table(string(names'),threshold','VariableNames',{'modulacion','umbral_teorico_dB'}),'umbrales.csv');
f=figure('Position',[0 0 1050 550]); colors=lines(3); hold on;
xx=0:.05:16;
for m=1:3
 semilogy(xx,theory(xx,m),'Color',colors(m,:),'DisplayName',[names{m} ' teoría']);
 a=rows(rows(:,1)==m,:); a=a(a(:,5)>0,:);
 errorbar(a(:,2),a(:,5),a(:,5)-a(:,7),a(:,8)-a(:,5),'o','Color',colors(m,:),'LineStyle','none','DisplayName',[names{m} ' simulación e IC 95%']);
end
set(gca,'YScale','log'); yline(1e-6,'k--','Objetivo','DisplayName','BER objetivo'); grid on;
xlabel('E_b/N_0 (dB)'); ylabel('BER'); ylim([1e-8 .3]); xlim([0 16]); legend('Location','southwest');
exportgraphics(f,'figuras/ber.png','Resolution',180);
f=figure('Position',[0 0 1200 400]);
for m=1:3
 subplot(1,3,m); b=dec2bin(0:2^ks(m)-1,ks(m))-'0'; s=map(b,m); plot(real(s),imag(s),'o','MarkerFaceColor',colors(m,:)); hold on;
 for j=1:length(s), text(real(s(j))+.025,imag(s(j))+.06,char(b(j,:)+'0'),'FontSize',9); end
 if m<3, xline(0,'k:'); if m==2,yline(0,'k:');end; else
  for t=[-2 0 2]/sqrt(10), xline(t,'k:'); yline(t,'k:'); end
 end
 axis equal; axis([-1.5 1.5 -1.5 1.5]); grid on; title(names{m}); xlabel('I / sqrt(E_s)'); ylabel('Q / sqrt(E_s)');
end
exportgraphics(f,'figuras/constelaciones.png','Resolution',180);
f=figure('Position',[0 0 1100 420]);
for m=[2 3]
 b=randi([0 1],2500,ks(m)); s=map(b,m); sig=sqrt(1/(2*ks(m)*10^(6/10))); r=s+sig*(randn(size(s))+1i*randn(size(s)));
 subplot(1,2,m-1); plot(real(r),imag(r),'.','MarkerSize',3); hold on; u=unique(s); plot(real(u),imag(u),'rx','MarkerSize',10);
 if m==2,xline(0,'k--');yline(0,'k--');else, for t=[-2 0 2]/sqrt(10),xline(t,'k--');yline(t,'k--');end;end
 axis equal; grid on; xlabel('I');ylabel('Q');title([names{m} ', E_b/N_0 = 6 dB']);
end
exportgraphics(f,'figuras/recibida.png','Resolution',180);
% Verificacion independiente con pulsos RRC finitos y filtro adaptado.
% fs=400 kHz, Rs=50 kbaud, fc=100 kHz en la ilustracion pasabanda.
sps=8; span=40; Rs=50000; fs=Rs*sps; db=11; N=10000000;
rr=[];
for alpha=[.2 .1]
 h=rrc(alpha,span,sps); g=conv(h,h); mid=(length(g)+1)/2;
 taps=g(mid+sps*(-span:span)); isi=sum(taps.^2)-taps(span+1)^2;
 e=0; n=0;
 while n<N
  ns=50000; b=randi([0 1],ns,2); s=map(b,2);
  u=zeros(ns*sps,1); u(1:sps:end)=s; tx=conv(u,h);
  sig=sqrt(1/(4*10^(db/10))); rx=tx+sig*(randn(size(tx))+1i*randn(size(tx)));
  y=conv(rx,h); idx=span*sps+1+(0:ns-1)*sps; bh=demap(y(idx),2);
  good=span+1:ns-span; e=e+nnz(b(good,:)~=bh(good,:)); n=n+2*numel(good);
 end
 rr=[rr;alpha length(h) isi n e e/n]; %#ok<AGROW>
 if alpha==.2
  t=(0:799)'/fs; sel=span*sps/2+(1:800); clean=sqrt(2)*real(tx(sel).*exp(1i*2*pi*100000*t)); noisy=sqrt(2)*real(rx(sel).*exp(1i*2*pi*100000*t));
  f=figure('Position',[0 0 1050 420]); plot(t(1:160)*1e6,noisy(1:160),'Color',[.65 .7 .8]);hold on;plot(t(1:160)*1e6,clean(1:160),'k');grid on;xlabel('Tiempo (microsegundos)');ylabel('Amplitud normalizada');legend('Recibida con AWGN','Transmitida');
  exportgraphics(f,'figuras/onda.png','Resolution',180);
 end
end
writetable(array2table(rr,'VariableNames',{'alpha','coeficientes','ISI_energia','bits','errores','BER'}),'resultados_rrc.csv');
f=figure('Position',[0 0 1050 440]); hold on;
freq=linspace(-80000,80000,4001); 
for alpha=[.2 .1]
 H=zeros(size(freq)); a=abs(freq); H(a<=(1-alpha)*Rs/2)=1;
 ix=a>(1-alpha)*Rs/2 & a<(1+alpha)*Rs/2;
 H(ix)=.5*(1+cos(pi/(alpha*Rs)*(a(ix)-(1-alpha)*Rs/2)));
 plot(freq/1000,H,'DisplayName',sprintf('QPSK alpha = %.1f',alpha));
end
xline(-28,'k--','Límite nuevo','HandleVisibility','off');xline(28,'k--','HandleVisibility','off');grid on;xlim([-40 40]);xlabel('Desplazamiento respecto a f_c (kHz)');ylabel('Densidad espectral ideal normalizada');legend('Location','south');
exportgraphics(f,'figuras/espectro.png','Resolution',180);
save('resultados.mat','T','threshold','rr','snrGrid');
fprintf('Finalizado en %.1f segundos. Umbrales: %.4f %.4f %.4f dB\n',toc,threshold);

function s=map(b,m)
 if m==1,s=1-2*b(:,1);elseif m==2,s=((1-2*b(:,1))+1i*(1-2*b(:,2)))/sqrt(2);else
  levels=[-3 -1 3 1]; I=levels(1+2*b(:,1)+b(:,2)); Q=levels(1+2*b(:,3)+b(:,4));s=(I(:)+1i*Q(:))/sqrt(10);
 end
end
function b=demap(r,m)
 if m==1,b=double(real(r)<0);elseif m==2,b=double([real(r)<0 imag(r)<0]);else
  x=real(r)*sqrt(10);y=imag(r)*sqrt(10);b=double([x>0 abs(x)<2 y>0 abs(y)<2]);
 end
end
function p=theory(db,m)
 g=10.^(db/10);Q=@(x) .5*erfc(x/sqrt(2));
 if m<3,p=Q(sqrt(2*g));else,a=sqrt(.8*g);p=.75*Q(a)+.5*Q(3*a)-.25*Q(5*a);end
end
function h=rrc(a,span,sps)
 t=(-span/2:1/sps:span/2)';h=zeros(size(t));
 for j=1:length(t)
  x=t(j);
  if abs(x)<1e-12,h(j)=1+a*(4/pi-1);
  elseif abs(abs(x)-1/(4*a))<1e-10,h(j)=a/sqrt(2)*((1+2/pi)*sin(pi/(4*a))+(1-2/pi)*cos(pi/(4*a)));
  else,h(j)=(sin(pi*x*(1-a))+4*a*x*cos(pi*x*(1+a)))/(pi*x*(1-(4*a*x)^2));end
 end
 h=h/sqrt(sum(h.^2));
end



