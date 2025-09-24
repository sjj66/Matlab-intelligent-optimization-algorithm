clc
clear all
close all
figure(1);
hold on;
%%定义函数
lb =1;ub =2;%自变量范围定义
ezplot('sin(10*pi*X)/X',[lb,ub]);%画函数曲线
xlabel('自变量/X')
ylabel('自变量/Y')
%%%GA算法参数设置
NIND= 40;%种群大小
MAXGEN = 20;%最大遗传代数
PRECI = 20;%个体长度
GGAP = 0.95;%代购
px = 0.7;%交叉概率
pm = 0.01;%变异概率
trace = zeros(2,MAXGEN);%结果初始矩阵
FiedldD = [PRECI;lb;ub;1;0;1;1];%区域情况描述
Chrom = crtbp(NIND,PRECI);
%%%开始优化
gen = 0;
X = bs2rv(Chrom,FiedldD);
Objv = sin(10*pi*X)./X;
while gen<MAXGEN
    FitnV = ranking(Objv);
    SelCh = select('sus',Chrom,FitnV,GGAP);
    SelCh = mut(SelCh,pm);
    X = bs2rv(SelCh,FiedldD);
    OjvSel = sin(10*pi*X)./X;
    [Chrom,Objv] = reins(Chrom,SelCh,1,1,Objv,OjvSel);
    X = bs2rv(Chrom,FiedldD);
    gen = gen+1;
    [Y,I] = min(Objv);
    trace(1,gen) = X(I);
    trace(2,gen) = Y;
end
plot(trace(1,:),trace(2,:),'bo');
grid on;
plot(X,Objv,'b*');
hold off
figure(2);
plot(1:MAXGEN,trace(2,:));
grid on
xlabel('遗传代数')
ylabel('解的变化')
title('进化过程')
bestY = trace(2,end);
bestX = trace(1,end);
fprintf(['最优解：\nX = ',num2str(bestX),'\nY = ',num2str(bestY),'\n'])




