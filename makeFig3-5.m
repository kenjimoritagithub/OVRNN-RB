% makeFig3-5

%% conduct simulations

% except Fig. 3M-P
clear all
seedbase = 25071400;
abase = 0.1;
g = 0.8;
drs = [0 0];
ndim = 40;
ns = 10;
nt = 4000;
nsim = 100;
for k0 = 1:6
    simseed = setrandoms(seedbase+k0);
    if k0 == 1
        iniPmean = -0.2;
        nd = 2;
        brdmode = 2;
    elseif k0 == 2
        iniPmean = -0.2;
        nd = 3;
        brdmode = 3;
    elseif k0 == 3
        iniPmean = -0.2;
        nd = 5;
        brdmode = 1;
    elseif k0 == 4
        iniPmean = 0.1;
        nd = 2;
        brdmode = 2;
    elseif k0 == 5
        iniPmean = 0.1;
        nd = 3;
        brdmode = 3;
    elseif k0 == 6
        iniPmean = 0.1;
        nd = 5;
        brdmode = 1;
    end
    P_set = NaN(ndim,ndim+4,nsim);
    for k1 = 1:3
        data.VDs_set{k0}{k1}{1} = NaN(nd,8,nsim); % cuetype1
        data.VDs_set{k0}{k1}{2} = NaN(nd,8,nsim); % cuetype2
        data.wbr{k0}{k1}{1} = NaN(nsim,nt); % r between w&bdc
        data.wbr{k0}{k1}{2} = NaN(nsim,nt); % r between wsd&bds
        data.meanPs{k0}{k1} = NaN(nsim,nt); % meanPs
        data.ef{k0}{k1} = NaN(nsim,2);
        for ksim = 1:nsim
            fprintf('%d-%d-%d\n',k0,k1,ksim);
            if k1 == 1
                [os,xs,Vs,VDs,ds,w,wsd,bdc,bds,wbrs,P,meanPs,ef] = OVRNNRB1(brdmode,1,abase,g,drs,ndim,ns,nd,nt,[],iniPmean,0);
                P_set(:,:,ksim) = P;
            elseif k1 == 2
                [os,xs,Vs,VDs,ds,w,wsd,bdc,bds,wbrs,P,meanPs,ef] = OVRNNRB1(brdmode,2,abase,g,drs,ndim,ns,nd,nt,[],iniPmean,0);
            elseif k1 == 3
                tmp_P = reshape(P_set(:,:,ksim),ndim*(ndim+4),1);
                tmp_P = tmp_P(randperm(ndim*(ndim+4)));
                P = reshape(tmp_P,ndim,ndim+4);
                [os,xs,Vs,VDs,ds,w,wsd,bdc,bds,wbrs,P,meanPs,ef] = OVRNNRB1(brdmode,2,abase,g,drs,ndim,ns,nd,nt,P,iniPmean,0);
            end
            data.ef{k0}{k1}(ksim,:) = ef;
            tmp_last_cue1 = find(os(1,:),1,'last');
            tmp_last_cue2 = find(os(2,:),1,'last');
            data.VDs_set{k0}{k1}{1}(:,:,ksim) = VDs(:,tmp_last_cue1-2:tmp_last_cue1+5);
            data.VDs_set{k0}{k1}{2}(:,:,ksim) = VDs(:,tmp_last_cue2-2:tmp_last_cue2+5);
            tmp_cue = find(sum(os(1:2,:),1));
            data.wbr{k0}{k1}{1}(ksim,:) = wbrs(1,tmp_cue);
            data.wbr{k0}{k1}{2}(ksim,:) = wbrs(2,tmp_cue);
            data.meanPs{k0}{k1}(ksim,:) = meanPs(tmp_cue);
        end
    end
end
save(['data_run_OVRNNRB1_' num2str(seedbase)],'data');

% for Fig.3M-P
clear all
simseed = setrandoms(25072501);
abase = 0.1;
g = 0.8;
drs = [0 0];
ndim = 40;
ns = 10;
nt = 4000;
nsim = 100;
iniPmean = -0.2;
nd = 2;
brdmode = 2;
data.VDs_set{1} = NaN(nd,8,nsim); % cuetype1
data.VDs_set{2} = NaN(nd,8,nsim); % cuetype2
data.wbr{1} = NaN(nsim,nt); % r between w&bdc
data.wbr{2} = NaN(nsim,nt); % r between wsd&bds
data.meanPs = NaN(nsim,nt); % meanPs
data.ef = NaN(nsim,2);
for ksim = 1:nsim
    fprintf('%d\n',ksim);
    [os,xs,Vs,VDs,ds,w,wsd,bdc,bds,wbrs,P,meanPs,ef] = OVRNNRB1SDfixed(brdmode,1,abase,g,drs,ndim,ns,nd,nt,[],iniPmean,0);
    data.ef(ksim,:) = ef;
    tmp_last_cue1 = find(os(1,:),1,'last');
    tmp_last_cue2 = find(os(2,:),1,'last');
    data.VDs_set{1}(:,:,ksim) = VDs(:,tmp_last_cue1-2:tmp_last_cue1+5);
    data.VDs_set{2}(:,:,ksim) = VDs(:,tmp_last_cue2-2:tmp_last_cue2+5);
    tmp_cue = find(sum(os(1:2,:),1));
    data.wbr{1}(ksim,:) = wbrs(1,tmp_cue);
    data.wbr{2}(ksim,:) = wbrs(2,tmp_cue);
    data.meanPs(ksim,:) = meanPs(tmp_cue);
end
save(['data_run_OVRNNRB1SDfixed_' num2str(simseed)],'data');

%% make figures

% Fig. 3-5 (except Fig. 3M-P)
load data_run_OVRNNRB1_25071400
for k0 = 1:6
    for k1 = 1:3 % modeltype
        OKi{k0}{k1} = find(sum(data.ef{k0}{k1},2) == 0);
    end
end
nsim = 100;
nt = 4000;
tmpcol = 'rbg';
clear tmplabel
tmplabel = 'CGK';
for k0 = 1
    for k1 = 1:3
        for k2 = 1:2 % cuetype
            F = figure;
            A = axes;
            hold on;
            axis([-2 5 -0.5 1.5]);
            P = plot([-2 5],[0 0],'k:');
            for k3 = 1:1+mod(k0,3) % DA units
                P = errorbar([-2:5],mean(data.VDs_set{k0}{k1}{k2}(k3,:,OKi{k0}{k1}),3),...
                    std(data.VDs_set{k0}{k1}{k2}(k3,:,OKi{k0}{k1}),0,3)/sqrt(length(OKi{k0}{k1})),[tmpcol(k3) '--']);
                P = plot([-2:5],mean(data.VDs_set{k0}{k1}{k2}(k3,:,OKi{k0}{k1}),3),tmpcol(k3));
            end
            set(A,'XTick',[-2:5],'XTickLabel',[-2:5],'YTick',[-0.5:0.5:1.5],'YTickLabel',[-0.5:0.5:1.5],'FontSize',40);
            print(F,'-depsc',['Fig3' tmplabel(k1) '_' num2str(k2) '_nOK' num2str(length(OKi{k0}{k1}))]);
        end
    end
end
for k0 = 2
    for k1 = 1
        for k2 = 1:2 % cuetype
            F = figure;
            A = axes;
            hold on;
            axis([-2 5 -0.5 1.5]);
            P = plot([-2 5],[0 0],'k:');
            for k3 = 1:1+mod(k0,3) % DA units
                P = errorbar([-2:5],mean(data.VDs_set{k0}{k1}{k2}(k3,:,OKi{k0}{k1}),3),...
                    std(data.VDs_set{k0}{k1}{k2}(k3,:,OKi{k0}{k1}),0,3)/sqrt(length(OKi{k0}{k1})),[tmpcol(k3) '--']);
                P = plot([-2:5],mean(data.VDs_set{k0}{k1}{k2}(k3,:,OKi{k0}{k1}),3),tmpcol(k3));
            end
            set(A,'XTick',[-2:5],'XTickLabel',[-2:5],'YTick',[-0.5:0.5:1.5],'YTickLabel',[-0.5:0.5:1.5],'FontSize',40);
            print(F,'-depsc',['Fig4D_' num2str(k2) '_nOK' num2str(length(OKi{k0}{k1}))]);
        end
    end
end
%
clear tmplabel
tmplabel{1} = 'BFJ';
tmplabel{2} = 'AEI';
for k0 = 1
    for k1 = 1:3
        for k2 = 1:2
            %
            F = figure;
            A = axes;
            hold on;
            axis([0 nt -0.5 0.8]);
            P = plot([0 nt],[0 0],'k:');
            P = plot([1:nt],mean(data.wbr{k0}{k1}{k2}(OKi{k0}{k1},:),1)+(std(data.wbr{k0}{k1}{k2}(OKi{k0}{k1},:),0,1)/sqrt(length(OKi{k0}{k1}))),'k--');
            P = plot([1:nt],mean(data.wbr{k0}{k1}{k2}(OKi{k0}{k1},:),1)-(std(data.wbr{k0}{k1}{k2}(OKi{k0}{k1},:),0,1)/sqrt(length(OKi{k0}{k1}))),'k--');
            P = plot([1:nt],mean(data.wbr{k0}{k1}{k2}(OKi{k0}{k1},:),1),'k');
            set(A,'XTick',[0:1000:nt],'XTickLabel',[],'YTick',[-0.4:0.2:0.8],'YTickLabel',[],'FontSize',40);
            print(F,'-depsc',['Fig3' tmplabel{k2}(k1) '_nOK' num2str(length(OKi{k0}{k1}))]);
        end
    end
end
clear tmplabel
tmplabel = 'AEI';
for k0 = 2:3
    for k1 = 1
        for k2 = 1:2
            %
            F = figure;
            A = axes;
            hold on;
            axis([0 nt -0.5 0.8]);
            P = plot([0 nt],[0 0],'k:');
            P = plot([1:nt],mean(data.wbr{k0}{k1}{k2}(OKi{k0}{k1},:),1)+(std(data.wbr{k0}{k1}{k2}(OKi{k0}{k1},:),0,1)/sqrt(length(OKi{k0}{k1}))),'k--');
            P = plot([1:nt],mean(data.wbr{k0}{k1}{k2}(OKi{k0}{k1},:),1)-(std(data.wbr{k0}{k1}{k2}(OKi{k0}{k1},:),0,1)/sqrt(length(OKi{k0}{k1}))),'k--');
            P = plot([1:nt],mean(data.wbr{k0}{k1}{k2}(OKi{k0}{k1},:),1),'k');
            set(A,'XTick',[0:1000:nt],'XTickLabel',[],'YTick',[-0.4:0.2:0.8],'YTickLabel',[],'FontSize',40);
            print(F,'-depsc',['Fig4' tmplabel(k0-1) '_nOK' num2str(length(OKi{k0}{k1}))]);
        end
    end
end
%
clear tmplabel
tmplabel = 'DHL';
for k0 = 1
    for k1 = 1:3
        %
        F = figure;
        A = axes;
        hold on;
        axis([0 nt -0.6 0.2]);
        P = plot([0 nt],[0 0],'k:');
        P = plot([1:nt],mean(data.meanPs{k0}{k1}(OKi{k0}{k1},:),1)+(std(data.meanPs{k0}{k1}(OKi{k0}{k1},:),0,1)/sqrt(length(OKi{k0}{k1}))),'k--');
        P = plot([1:nt],mean(data.meanPs{k0}{k1}(OKi{k0}{k1},:),1)-(std(data.meanPs{k0}{k1}(OKi{k0}{k1},:),0,1)/sqrt(length(OKi{k0}{k1}))),'k--');
        P = plot([1:nt],mean(data.meanPs{k0}{k1}(OKi{k0}{k1},:),1),'k');
        set(A,'XTick',[0:1000:nt],'XTickLabel',[],'YTick',[-0.6:0.2:0.2],'YTickLabel',[],'FontSize',40);
        print(F,'-depsc',['Fig3' tmplabel(k1) '_nOK' num2str(length(OKi{k0}{k1}))]);
    end
end
clear tmplabel
tmplabel = 'CGK';
for k0 = 2:3
    for k1 = 1
        %
        F = figure;
        A = axes;
        hold on;
        axis([0 nt -0.6 0.2]);
        P = plot([0 nt],[0 0],'k:');
        P = plot([1:nt],mean(data.meanPs{k0}{k1}(OKi{k0}{k1},:),1)+(std(data.meanPs{k0}{k1}(OKi{k0}{k1},:),0,1)/sqrt(length(OKi{k0}{k1}))),'k--');
        P = plot([1:nt],mean(data.meanPs{k0}{k1}(OKi{k0}{k1},:),1)-(std(data.meanPs{k0}{k1}(OKi{k0}{k1},:),0,1)/sqrt(length(OKi{k0}{k1}))),'k--');
        P = plot([1:nt],mean(data.meanPs{k0}{k1}(OKi{k0}{k1},:),1),'k');
        set(A,'XTick',[0:1000:nt],'XTickLabel',[],'YTick',[-0.6:0.2:0.2],'YTickLabel',[],'FontSize',40);
        print(F,'-depsc',['Fig4' tmplabel(k0-1) '_nOK' num2str(length(OKi{k0}{k1}))]);
    end
end
clear tmplabel
tmplabel{1} = 'BEH';
tmplabel{2} = 'ADG';
for k0 = 4
    for k1 = 1:3
        for k2 = 1:2
            %
            F = figure;
            A = axes;
            hold on;
            axis([0 nt -0.5 0.8]);
            P = plot([0 nt],[0 0],'k:');
            P = plot([1:nt],mean(data.wbr{k0}{k1}{k2}(OKi{k0}{k1},:),1)+(std(data.wbr{k0}{k1}{k2}(OKi{k0}{k1},:),0,1)/sqrt(length(OKi{k0}{k1}))),'k--');
            P = plot([1:nt],mean(data.wbr{k0}{k1}{k2}(OKi{k0}{k1},:),1)-(std(data.wbr{k0}{k1}{k2}(OKi{k0}{k1},:),0,1)/sqrt(length(OKi{k0}{k1}))),'k--');
            P = plot([1:nt],mean(data.wbr{k0}{k1}{k2}(OKi{k0}{k1},:),1),'k');
            set(A,'XTick',[0:1000:nt],'XTickLabel',[],'YTick',[-0.4:0.2:0.8],'YTickLabel',[],'FontSize',40);
            print(F,'-depsc',['Fig5' tmplabel{k2}(k1) '_nOK' num2str(length(OKi{k0}{k1}))]);
        end
    end
end

% Fig. 3M-P
load data_run_OVRNNRB1SDfixed_25072501
tmpVmax = NaN(nsim,1);
for ksim = 1:nsim
    tmpVmax(ksim) = max(max(max(data.VDs_set{1}(:,:,ksim))), max(max(data.VDs_set{2}(:,:,ksim))));
end
OKi = find((sum(data.ef,2)==0) & tmpVmax<=2);
tmpcol = 'rbg';
nsim = 100;
for k2 = 1:2 % cuetype
    F = figure;
    A = axes;
    hold on;
    axis([-2 5 -0.5 1.5]);
    P = plot([-2 5],[0 0],'k:');
    for k3 = 1:2
        P = errorbar([-2:5],mean(data.VDs_set{k2}(k3,:,OKi),3),...
            std(data.VDs_set{k2}(k3,:,OKi),0,3)/sqrt(length(OKi)),[tmpcol(k3) '--']);
        P = plot([-2:5],mean(data.VDs_set{k2}(k3,:,OKi),3),tmpcol(k3));
    end
    set(A,'XTick',[-2:5],'XTickLabel',[-2:5],'YTick',[-0.5:0.5:1.5],'YTickLabel',[-0.5:0.5:1.5],'FontSize',40);
    print(F,'-depsc',['Fig3O_' num2str(k2) '_nOK' num2str(length(OKi))]);
end
%
nt = 4000;
clear tmplabel
tmplabel = 'NM';
for k2 = 1:2
    %
    F = figure;
    A = axes;
    hold on;
    axis([0 nt -0.5 0.8]);
    P = plot([0 nt],[0 0],'k:');
    P = plot([1:nt],mean(data.wbr{k2}(OKi,:),1)+(std(data.wbr{k2}(OKi,:),0,1)/sqrt(length(OKi))),'k--');
    P = plot([1:nt],mean(data.wbr{k2}(OKi,:),1)-(std(data.wbr{k2}(OKi,:),0,1)/sqrt(length(OKi))),'k--');
    P = plot([1:nt],mean(data.wbr{k2}(OKi,:),1),'k');
    set(A,'XTick',[0:1000:nt],'XTickLabel',[],'YTick',[-0.4:0.2:0.8],'YTickLabel',[],'FontSize',40);
    print(F,'-depsc',['Fig3' tmplabel(k2) '_nOK' num2str(length(OKi))]);
end
%
F = figure;
A = axes;
hold on;
axis([0 nt -0.6 0.2]);
P = plot([0 nt],[0 0],'k:');
P = plot([1:nt],mean(data.meanPs(OKi,:),1)+(std(data.meanPs(OKi,:),0,1)/sqrt(length(OKi))),'k--');
P = plot([1:nt],mean(data.meanPs(OKi,:),1)-(std(data.meanPs(OKi,:),0,1)/sqrt(length(OKi))),'k--');
P = plot([1:nt],mean(data.meanPs(OKi,:),1),'k');
set(A,'XTick',[0:1000:nt],'XTickLabel',[],'YTick',[-0.6:0.2:0.2],'YTickLabel',[],'FontSize',40);
print(F,'-depsc',['Fig3P_nOK' num2str(length(OKi))]);
