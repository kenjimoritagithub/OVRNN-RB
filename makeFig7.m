% makeFig7

%
clear all
seedbase = 25071500;
abase = 0.1;
g = 0.8;
drs = [0 0];
ndim = 40;
ns = 2;
nd = 2;
nt = 200;
nsim = 100;
for k0 = 1:2
    simseed = setrandoms(seedbase+k0);
    if k0 == 1
        iniPmean = -0.2;
    elseif k0 == 2
        iniPmean = 0.1;
    end
    data{k0}.w = NaN(ns,ndim,nsim);
    data{k0}.wsd = NaN(nd,ns,nsim);
    data{k0}.wsd_seq = NaN(2,nt,nsim);
    data{k0}.wbr{1} = NaN(nsim,nt); % r between w&bdc
    data{k0}.wbr{2} = NaN(nsim,nt); % r between wsd&bds
    for ksim = 1:nsim
        fprintf('%d-%d\n',k0,ksim);
        [os,xs,Vs,VDs,ds,w,wsd,wsd_seq,bdc,bds,wbrs,P,meanPs,ef] = OVRNNRB1s2d2fixed(1,abase,g,drs,ndim,nt,[],iniPmean,0);
        tmp = find(sum(os(1:2,:),1),50,'first'); tmp_50th_cue = tmp(end);
        tmp = find(sum(os(1:2,:),1),51,'first'); tmp_51th_cue = tmp(end);
        tmp = find(sum(os(1:2,:),1),150,'first'); tmp_150th_cue = tmp(end);
        tmp = find(sum(os(1:2,:),1),151,'first'); tmp_151th_cue = tmp(end);
        data{k0}.xs50th{ksim} = xs(:,tmp_50th_cue:tmp_51th_cue);
        data{k0}.xs150th{ksim} = xs(:,tmp_150th_cue:tmp_151th_cue);
        data{k0}.ds50th{ksim} = ds(:,tmp_50th_cue-1:tmp_51th_cue-1);
        data{k0}.ds150th{ksim} = ds(:,tmp_150th_cue-1:tmp_151th_cue-1);
        data{k0}.types50th150th{ksim} = [2-os(1,tmp_50th_cue) 2-os(1,tmp_150th_cue)]; % trial(cue/reward) type (1 or 2)
        data{k0}.w(:,:,ksim) = w;
        data{k0}.wsd(:,:,ksim) = wsd;
        data{k0}.wsd_seq(:,:,ksim) = wsd_seq;
        tmp_cue = find(sum(os(1:2,:),1));
        data{k0}.wbr{1}(ksim,:) = wbrs(1,tmp_cue);
        data{k0}.wbr{2}(ksim,:) = wbrs(2,tmp_cue);
    end
end
save(['data_Fig6rev_' num2str(seedbase)],'data');

% make figures
clear tmplabel
tmplabel = 'BC';
for k0 = 1:2
    F = figure;
    A = axes;
    hold on;
    axis([0 nt 0 0.2]);
    P = plot([1:nt],mean(data{k0}.wsd_seq(1,:,:),3)+std(data{k0}.wsd_seq(1,:,:),0,3)/sqrt(nsim),'k:');
    P = plot([1:nt],mean(data{k0}.wsd_seq(1,:,:),3)-std(data{k0}.wsd_seq(1,:,:),0,3)/sqrt(nsim),'k:');
    P = plot([1:nt],mean(data{k0}.wsd_seq(1,:,:),3),'k');
    P = plot([1:nt],mean(data{k0}.wsd_seq(2,:,:),3)+std(data{k0}.wsd_seq(2,:,:),0,3)/sqrt(nsim),'m:');
    P = plot([1:nt],mean(data{k0}.wsd_seq(2,:,:),3)-std(data{k0}.wsd_seq(2,:,:),0,3)/sqrt(nsim),'m:');
    P = plot([1:nt],mean(data{k0}.wsd_seq(2,:,:),3),'m');
    set(A,'XTick',[0:50:nt],'XTickLabel',[],'YTick',[0:0.05:0.2],'YTickLabel',[],'FontSize',40);
    print(F,'-depsc',['Fig7' tmplabel(k0)]);
end
%
r_xs_2_6_in150_ex50 = NaN(2,nsim);
ds_7{1} = NaN(7,nsim); % in150
ds_7{2} = NaN(7,nsim); % ex50
meanxs_7{1} = NaN(7,nsim); % in150
meanxs_7{2} = NaN(7,nsim); % ex50
for ksim = 1:nsim
    [tmp_r,tmp_p] = corrcoef(data{1}.xs150th{ksim}(:,2),data{1}.xs150th{ksim}(:,6));
    r_xs_2_6_in150_ex50(1,ksim) = tmp_r(1,2);
    [tmp_r,tmp_p] = corrcoef(data{2}.xs50th{ksim}(:,2),data{2}.xs50th{ksim}(:,6));
    r_xs_2_6_in150_ex50(2,ksim) = tmp_r(1,2);
    ds_7{1}(:,ksim) = data{1}.ds150th{ksim}(data{1}.types50th150th{ksim}(2),1:7)';
    ds_7{2}(:,ksim) = data{2}.ds50th{ksim}(data{2}.types50th150th{ksim}(1),1:7)';
    meanxs_7{1}(:,ksim) = mean(data{1}.xs150th{ksim}(:,1:7),1)';
    meanxs_7{2}(:,ksim) = mean(data{2}.xs50th{ksim}(:,1:7),1)';
end
%
tmp_FG = 'FG';
for k0 = 1:2
    F = figure;
    A = axes;
    hold on;
    axis([1 7 -0.2 1]);
    P = plot([1 7],[0 0],'k:');
    P = errorbar([1:7],mean(meanxs_7{k0},2),std(meanxs_7{k0},0,2),'k--');
    P = plot([1:7],mean(meanxs_7{k0},2),'k');
    P = errorbar([1:7],mean(ds_7{k0},2),std(ds_7{k0},0,2),'r--');
    P = plot([1:7],mean(ds_7{k0},2),'r');
    set(A,'XTick',[1:7],'XTickLabel',[],'YTick',[-0.2:0.2:1],'YTickLabel',[]);
    print(F,'-depsc',['Fig7' tmp_FG(k0)]);
end
%
tmp_HI = 'HI';
min(r_xs_2_6_in150_ex50(1,:)) % 0.5251
min(r_xs_2_6_in150_ex50(2,:)) % 0.8492
for k = 1:2
    F = figure;
    A = axes;
    hold on;
    axis([0.5 1 0 60]);
    tmp_hist = hist(r_xs_2_6_in150_ex50(k,:),[0.51:0.02:0.99]);
    P = bar([0.51:0.02:0.99],tmp_hist);
    set(P,'FaceColor',0.5*[1 1 1]);
    shading flat
    set(A,'XTick',[0.5:0.1:1],'XTickLabel',[],'YTick',[0:10:60],'YTickLabel',[],'PlotBoxAspectRatio',[2.5 1 1]);
    print(F,'-depsc',['Fig7' tmp_HI(k)]);
end
