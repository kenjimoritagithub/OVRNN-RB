% makeFig11

%% simulation
clear all
seedbase = 25102800;
abase = 0.1;
aSDpara = [1000 2000 3000 4000];
g = 0.8;
drs = [0 0];
ndim = 40;
ns = 10;
nd = 2;
brdmode = 2;
modeltype = 1;
nt = 4000;
nsim = 100;
for k0 = 1
    simseed = setrandoms(seedbase+k0);
    data.VDs_set3500{k0}{1} = NaN(nd,13,nsim); % cuetype1 before 3500th trial
    data.VDs_set3500{k0}{2} = NaN(nd,13,nsim); % cuetype2 before 3500th trial
    data.VDs_set{k0}{1} = NaN(nd,13,nsim); % cuetype1
    data.VDs_set{k0}{2} = NaN(nd,13,nsim); % cuetype2
    data.wbr{k0}{1} = NaN(nsim,nt); % r between w&bdc
    data.wbr{k0}{2} = NaN(nsim,nt); % r between wsd&bds
    data.meanPs{k0} = NaN(nsim,nt); % meanPs
    data.ef{k0} = NaN(nsim,2);
    for ksim = 1:nsim
        fprintf('%d-%d\n',k0,ksim);
        [os,xs,Vs,VDs,ds,w,wsd,bdc,bds,wbrs,P,meanPs,ef] = OVRNNRB1SDplamani(brdmode,modeltype,abase,aSDpara,g,drs,ndim,ns,nd,nt,[],-0.2,[1 2001 4000 0.0001],0);
        data.ef{k0}(ksim,:) = ef;
        tmp = find(sum(os(1:2,:),1),3500,'first'); tmp_3500th_cue = tmp(end);
        tmp = find(os(1,1:tmp_3500th_cue),2,'last'); tmp_3500th_last2_cue1 = tmp(1);
        tmp = find(os(2,1:tmp_3500th_cue),2,'last'); tmp_3500th_last2_cue2 = tmp(1);
        data.VDs_set3500{k0}{1}(:,:,ksim) = VDs(:,tmp_3500th_last2_cue1-2:tmp_3500th_last2_cue1+10);
        data.VDs_set3500{k0}{2}(:,:,ksim) = VDs(:,tmp_3500th_last2_cue2-2:tmp_3500th_last2_cue2+10);
        tmp = find(os(1,:),2,'last'); tmp_last2_cue1 = tmp(1);
        tmp = find(os(2,:),2,'last'); tmp_last2_cue2 = tmp(1);
        data.VDs_set{k0}{1}(:,:,ksim) = VDs(:,tmp_last2_cue1-2:tmp_last2_cue1+10);
        data.VDs_set{k0}{2}(:,:,ksim) = VDs(:,tmp_last2_cue2-2:tmp_last2_cue2+10);
        tmp_cue = find(sum(os(1:2,:),1));
        data.wbr{k0}{1}(ksim,:) = wbrs(1,tmp_cue);
        data.wbr{k0}{2}(ksim,:) = wbrs(2,tmp_cue);
        data.meanPs{k0}(ksim,:) = meanPs(tmp_cue);
    end
end
save(['data_OVRNNRB1_SDpla_mani2_' num2str(seedbase)],'data');

%% make figures

%
load data_OVRNNRB1_SDpla_mani2_25102800
sims{1}{1} = []; % 3500th trial, credit assignment OK
sims{1}{2} = []; % 3500th trial, credit assignment no
sims{2}{1} = []; % 4000th trial, credit assignment OK
sims{2}{2} = []; % 4000th trial, credit assignment no
for ksim = 1:nsim
    %
    meanVD = (mean(data.VDs_set3500{1}{1}(:,:,ksim),1) + mean(data.VDs_set3500{1}{2}(:,:,ksim),1))/2;
    if (meanVD(4)<meanVD(6)) && (meanVD(6)>meanVD(8))
        sims{1}{1} = [sims{1}{1}, ksim];
    elseif meanVD(6)<meanVD(8)
        sims{1}{2} = [sims{1}{2}, ksim];
    end
    %
    meanVD = (mean(data.VDs_set{1}{1}(:,:,ksim),1) + mean(data.VDs_set{1}{2}(:,:,ksim),1))/2;
    if (meanVD(4)<meanVD(6)) && (meanVD(6)>meanVD(8))
        sims{2}{1} = [sims{2}{1}, ksim];
    elseif meanVD(6)<meanVD(8)
        sims{2}{2} = [sims{2}{2}, ksim];
    end
end

%
tmpcol = 'rb';
nsim = 100;
clear tmplabel
tmplabel = 'EK';
tmp_BF = 'BF';
k0 = 1;
for k4 = 1:2
    for k2 = 1:2 % cuetype
        F = figure;
        A = axes;
        hold on;
        axis([-2 10 -0.5 1.5]);
        P = plot([-2 10],[0 0],'k:');
        for k3 = 1:2 % DA units
            P = errorbar([-2:10],mean(data.VDs_set3500{k0}{k2}(k3,:,sims{1}{k4}),3),std(data.VDs_set3500{k0}{k2}(k3,:,sims{1}{k4}),0,3)/sqrt(length(sims{1}{k4})),[tmpcol(k3) '--']);
            P = plot([-2:10],mean(data.VDs_set3500{k0}{k2}(k3,:,sims{1}{k4}),3),tmpcol(k3));
        end
        set(A,'XTick',[-2:10],'XTickLabel',[-2:10],'YTick',[-0.5:0.5:1.5],'YTickLabel',[-0.5:0.5:1.5],'FontSize',40);
        print(F,'-depsc',['Fig11' tmp_BF(k4) '_' num2str(k2)]);
    end
end
%
clear tmplabel
tmplabel{1} = 'DJ';
tmplabel{2} = 'CI';
tmp_DEHI = ['EI';'DH'];
k0 = 1;
for k4 = 1:2
    for k2 = 1:2
        %
        F = figure;
        A = axes;
        hold on;
        axis([0 nt -0.5 0.8]);
        P = plot([0 nt],[0 0],'k:');
        P = plot([1000 1000],[-0.5 0.8],'k--');
        P = plot([2000 2000],[-0.5 0.8],'k--');
        P = plot([3000 3000],[-0.5 0.8],'k--');
        P = plot([3500 3500],[-0.5 0.8],'k-.');
        [m,s] = meansemNaNomit(data.wbr{k0}{k2}(sims{1}{k4},:));
        P = plot([1:nt],m+s,'r');
        P = plot([1:nt],m-s,'r');
        P = plot([1:nt],m,'k');
        set(A,'XTick',[0:1000:nt],'XTickLabel',[],'YTick',[-0.4:0.2:0.8],'YTickLabel',[],'FontSize',40);
        print(F,'-depsc',['Fig11' tmp_DEHI(k2,k4)]);
    end
end
%
clear tmplabel
tmplabel = 'AG';
tmp_CG = 'CG';
k0 = 1;
for k4 = 1:2
    F = figure;
    A = axes;
    hold on;
    axis([0 nt -0.6 1]);
    P = plot([0 nt],[0 0],'k:');
    P = plot([1000 1000],[-0.6 1],'k--');
    P = plot([2000 2000],[-0.6 1],'k--');
    P = plot([2000 2000],[-0.6 1],'k--');
    P = plot([3000 3000],[-0.6 1],'k--');
    P = plot([3500 3500],[-0.6 1],'k-.');
    [m,s] = meansemNaNomit(data.meanPs{k0}(sims{1}{k4},:));
    P = plot([1:nt],m+s,'r');
    P = plot([1:nt],m-s,'r');
    P = plot([1:nt],m,'k');
    set(A,'XTick',[0:1000:nt],'XTickLabel',[],'YTick',[-0.6:0.2:1],'YTickLabel',[],'FontSize',40);
    print(F,'-depsc',['Fig11' tmp_CG(k4)]);
end
%
aSDmodu_set = NaN(1,nt);
for currtrial = 1:nt
    if currtrial <= aSDpara(3)
        aSDmodu_set(currtrial) = max(0,1 - (max(0,(currtrial - aSDpara(1)))/(aSDpara(2) - aSDpara(1)))); % change of learning rate for striatum-DA weights
    else
        aSDmodu_set(currtrial) = min(1,(currtrial - aSDpara(3))/(aSDpara(4) - aSDpara(3)));
    end
end
F = figure;
A = axes;
hold on;
axis([0 nt 0 1]);
P = plot([1000 1000],[0 1],'k--');
P = plot([2000 2000],[0 1],'k--');
P = plot([3000 3000],[0 1],'k--');
P = plot([3500 3500],[0 1],'k-.');
P = plot([1:nt],aSDmodu_set,'k');
set(A,'XTick',[0:1000:nt],'XTickLabel',[],'YTick',[0:0.2:1],'YTickLabel',[],'FontSize',40);
print(F,'-depsc','Fig11A');
