% makeFig12

%% simulations

%
clear all
simseed = setrandoms(25122601);
abase = 0.1;
g = 0.8;
drs = [0 0];
ndim = 40;
ns = 10;
nt = 4000;
nsim = 1000;
%
iniPmean = 0.1;
nd = 2;
brdmode = 2;
%
data.VDs_set{1} = NaN(nd,8,nsim); % cuetype1
data.VDs_set{2} = NaN(nd,8,nsim); % cuetype2
data.wbr{1} = NaN(nsim,nt); % r between w&bdc
data.wbr{2} = NaN(nsim,nt); % r between wsd&bds
data.meanPs = NaN(nsim,nt); % meanPs
data.ef = NaN(nsim,2);
for ksim = 1:nsim
    fprintf('%d\n',ksim);
    [os,xs,Vs,VDs,ds,w,wsd,bdc,bds,wbrs,P,meanPs,ef] = OVRNNRB1(brdmode,1,abase,g,drs,ndim,ns,nd,nt,[],iniPmean,0);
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
save(['data_run_OVRNNRB1_g0p8_' num2str(simseed)],'data');

%
clear all
simseed = setrandoms(25122602);
abase = 0.1;
g = 0.7;
drs = [0 0];
ndim = 40;
ns = 10;
nt = 4000;
nsim = 1000;
%
iniPmean = 0.1;
nd = 2;
brdmode = 2;
%
data.VDs_set{1} = NaN(nd,8,nsim); % cuetype1
data.VDs_set{2} = NaN(nd,8,nsim); % cuetype2
data.wbr{1} = NaN(nsim,nt); % r between w&bdc
data.wbr{2} = NaN(nsim,nt); % r between wsd&bds
data.meanPs = NaN(nsim,nt); % meanPs
data.ef = NaN(nsim,2);
for ksim = 1:nsim
    fprintf('%d\n',ksim);
    [os,xs,Vs,VDs,ds,w,wsd,bdc,bds,wbrs,P,meanPs,ef] = OVRNNRB1(brdmode,1,abase,g,drs,ndim,ns,nd,nt,[],iniPmean,0);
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
save(['data_run_OVRNNRB1_g0p7_' num2str(simseed)],'data');

%% make figures

%
load data_run_OVRNNRB1_g0p8_25122601 % data for the case of gamma=0.8
OKi = find(sum(data.ef,2) == 0);
tmpcol = 'rbg';
%
clear tmplabel
tmplabel = 'BA';
for k2 = 1:2
    %
    F = figure;
    A = axes;
    hold on;
    axis([0 1500 -0.4 0.4]);
    P = plot([0 1500],[0 0],'k:');
    P = plot([1:1500],mean(data.wbr{k2}(OKi,1:1500),1)+(std(data.wbr{k2}(OKi,1:1500),0,1)/sqrt(length(OKi))),'k--');
    P = plot([1:1500],mean(data.wbr{k2}(OKi,1:1500),1)-(std(data.wbr{k2}(OKi,1:1500),0,1)/sqrt(length(OKi))),'k--');
    P = plot([1:1500],mean(data.wbr{k2}(OKi,1:1500),1),'k');
    set(A,'XTick',[0:500:1500],'XTickLabel',[],'YTick',[-0.4:0.2:0.4],'YTickLabel',[],'FontSize',40);
    print(F,'-depsc',['Fig12' tmplabel(k2) '_nOK' num2str(length(OKi))]);
end
%
F = figure;
A = axes;
hold on;
axis([0 1500 -0.1 0.2]);
P = plot([0 1500],[0 0],'k:');
P = plot([1:1500],mean(data.meanPs(OKi,1:1500),1)+(std(data.meanPs(OKi,1:1500),0,1)/sqrt(length(OKi))),'k--');
P = plot([1:1500],mean(data.meanPs(OKi,1:1500),1)-(std(data.meanPs(OKi,1:1500),0,1)/sqrt(length(OKi))),'k--');
P = plot([1:1500],mean(data.meanPs(OKi,1:1500),1),'k');
set(A,'XTick',[0:500:1500],'XTickLabel',[],'YTick',[0:0.2:0.2],'YTickLabel',[],'FontSize',40);
print(F,'-depsc',['Fig12C_nOK' num2str(length(OKi))]);

%
load data_run_OVRNNRB1_g0p7_25122602 % data for the case of gamma=0.7
OKi = find(sum(data.ef,2) == 0);
tmpcol = 'rbg';
%
clear tmplabel
tmplabel = 'ED';
for k2 = 1:2
    %
    F = figure;
    A = axes;
    hold on;
    axis([0 1500 -0.4 0.4]);
    P = plot([0 1500],[0 0],'k:');
    P = plot([1:1500],mean(data.wbr{k2}(OKi,1:1500),1)+(std(data.wbr{k2}(OKi,1:1500),0,1)/sqrt(length(OKi))),'k--');
    P = plot([1:1500],mean(data.wbr{k2}(OKi,1:1500),1)-(std(data.wbr{k2}(OKi,1:1500),0,1)/sqrt(length(OKi))),'k--');
    P = plot([1:1500],mean(data.wbr{k2}(OKi,1:1500),1),'k');
    set(A,'XTick',[0:500:1500],'XTickLabel',[],'YTick',[-0.4:0.2:0.4],'YTickLabel',[],'FontSize',40);
    print(F,'-depsc',['Fig12' tmplabel(k2) '_nOK' num2str(length(OKi))]);
end
%
F = figure;
A = axes;
hold on;
axis([0 1500 -0.1 0.2]);
P = plot([0 1500],[0 0],'k:');
P = plot([1:1500],mean(data.meanPs(OKi,1:1500),1)+(std(data.meanPs(OKi,1:1500),0,1)/sqrt(length(OKi))),'k--');
P = plot([1:1500],mean(data.meanPs(OKi,1:1500),1)-(std(data.meanPs(OKi,1:1500),0,1)/sqrt(length(OKi))),'k--');
P = plot([1:1500],mean(data.meanPs(OKi,1:1500),1),'k');
set(A,'XTick',[0:500:1500],'XTickLabel',[],'YTick',[0:0.2:0.2],'YTickLabel',[],'FontSize',40);
print(F,'-depsc',['Fig12F_nOK' num2str(length(OKi))]);
