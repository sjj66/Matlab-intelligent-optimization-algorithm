function y =fun(x)%%适应度函数
y = -5*sin(x(1))*sin((2))*sin((3))*sin((4))*sin((5))-sin(5*x(1))*sin(5*x(2))*sin(5*x(3))*sin(5*x(4))*sin(5*x(5))+8;
end

function ret = select(individuals,sizepop)%%选择操作
individuals.fitness =1./(individuals.fitness);
sumfitness = sum(individuals.fitness);
sumf = individuals.fitness./sumfitness;
index=[];
for i = 1:sizepop
    pick = rand;
    while pick ==0
        pick =rand;
    end
    for j =1:sizepop
        pick =pick -sumf(j);
        if pick<0
            index =[index j];
            break;
        end
    end
end
individuals.chrom = individuals.chrom(index,:);
individuals.fitness = individuals.fitness(index);
ret = individuals;
end
%%交叉操作
function ret = Cross(pcross,lenchrom,chrom,sizepop,bound)
for i =1:sizepop
    pick = rand(1,2);
    while prod(pick)==0
        pick = rand(1,2);
    end
    index =ceil(pick*sizepop);
    %%？？？
    pick = rand(1,2);
    while prod(pick) ==0
        pick =rand;
    end
    if pick>pcross
        continue;
    end
    if pick>pcross
        continue;
    end
    flag = 0;
    while flag ==0;
        pick = rand;
    end
    pos = ceil(pick.*sum(lenchrom));
    pick = rand;
    v1 = chrom(index(1),pos);
    v2 = chrom(index(2),pos);
    chrom(index(1),pos) = pick*v2+(1 - pick)*v1;
    chrom(index(2),pos) = pick*v1+(1 - pick)*v2;
    flag1 = test(lenchrom,bound,chrom(index(1),:),fcode);
    flag2 = test(lenchrom,bound,chrom(index(2),:),fcode);
    if flag1*flag2 ==0
        flag =0;
    else flag =1;
       end
   end
end
ret =chrom;


function ret = Mutation(pmutation,lenchrom,chrom,sizepoppop,bound)
for i=1:sizepop
    pick = rand;
    while pick ==0
        pick = rand;
    end
    index=ceil(pick*sizepop);
    pick = rand;
    if pick>pmutation
        continue;
    end
    flag =0;
    while flag ==0
        pick  = rand;
        while pick ==0
            pick = rand;
        end
        pos = ceil(pick*sum(lenchrom));
        v = chrom(i,pos);
        v1 = v-bound(pos,1);
        v2 = bound(pos,2)-v;
        pick = rand;
        if pick>0.5
            delta = v2*(1-pick^((1-pop(1)/pop(2))^2));
            chrom(i,pos) = v+delta;
        else
            delta = v1*(1-pick^((1-pop(1)/pop(2))^2));
            chrom(i,pos) = v-delta;
        end
            flag = test(lenchrom,bound,chrom(i,:),fcode);
        end
end
end


function ret = nonlinear(chrom,sizepop)
for i =1:sizepop
    x = fmincon(inline('-5*sin(x(1))*sin(x(2))*sin(x(3))*sin(x(4))*sin(x(5))-sin(5*x(1))*sin(5*x(2))*sin(5*x(3))*sin(5*x(4))*sin(5*x(5))'),
    chrom(i,:)',[],[],[],[],[0 0 0 0 0],[2.8274 2.8274 2.8274 2.8274 2.8274]);
    ret(i,:) = x';
end

clc
clear
maxgen=200;
sizepop =20;
pcross =[0.6];
pmutation =[0.01];



       