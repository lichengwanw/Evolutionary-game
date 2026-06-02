function result = fc1(ic1,ic2,~,~,Z,N,combMatrix,Pi_C1)
result = 0;
for jc1=0:N-1
        for jc2 = 0:N-1-jc1
            jd2 = N-1-jc1-jc2;
            if jc1<=ic1-1 && jc2<=ic2 && jd2<=Z-ic1-ic2
                result = result + combMatrix(ic1,jc1+1)*combMatrix(ic2+1,jc2+1)*combMatrix(Z-ic1-ic2+1,jd2+1)/combMatrix(Z,N)*Pi_C1(jc1+2,jc2+1);
            else
                result = result + 0;
            end
        end
end