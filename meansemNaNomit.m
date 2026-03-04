function [m,s] = meansemNaNomit(inp)

m = NaN(1,size(inp,2));
s = NaN(1,size(inp,2));

for k = 1:size(inp,2)
    tmp = inp(~isnan(inp(:,k)),k);
    m(k) = mean(tmp);
    s(k) = std(tmp,0)/sqrt(length(tmp));
end
