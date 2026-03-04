% makeFig6

%
simseed = setrandoms(25091301);
almode_set = [1 -1];
sali_set = [2 -1; -1 2];
ns = 10;
nd = 2;
nsim = 100;
tmp_ABCD = ['AC'; 'BD'];
for k1 = 1:length(almode_set)
    almode = almode_set(k1);
    for k2 = 1:length(sali_set)
        sali = sali_set(k2,:);
        modulated_set{k1}{k2} = NaN(2,nsim);
        for ksim = 1:nsim
            bds = rand(ns,nd)/nd; % fixed random connections from dopamine neurons to striatal neurons
            if almode == 1
                wsd = bds';
            elseif almode == -1
                wsd = [bds(:,2) bds(:,1)]';
            end
            modu = 1 + bds*sali_set(k2,:)';
            stract = rand(ns,1); % striatum-unit activity
            modulated_set{k1}{k2}(:,ksim) = wsd * (diag(modu)*stract);
        end
    end
end
%
for k1 = 1:length(almode_set)
    for k2 = 1:length(sali_set)
        F = figure;
        A = axes;
        hold on;
        axis([0 3 0 3.8]);
        P = bar([1 2],mean(modulated_set{k1}{k2},2));
        shading flat
        set(P,'FaceColor',0.5*[1 1 1]);
        for ksim = 1:nsim
            P = plot([1 2],modulated_set{k1}{k2}(:,ksim),'k');
        end
        P = errorbar([1 2],mean(modulated_set{k1}{k2},2),std(modulated_set{k1}{k2},0,2)/sqrt(nsim),'k.');
        set(A,'XTick',[1 2],'XTickLabel',[],'YTick',[0:0.5:3.5],'YTickLabel',[],'FontSize',40);
        print(F,'-depsc',['Fig6' tmp_ABCD(k2,k1)]);
    end
end
