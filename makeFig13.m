% makeFig13

%% example
vec1 = [7 8 9]';
vec2 = [1 1 5]';
vec3 = [5 3 1]';
vec4 = [0 0 7]';
%
wbcs12 = vec1'*vec2/(sqrt(sum(vec1.*vec1))*sqrt(sum(vec2.*vec2)));
[r12,p] = corrcoef(vec1,vec2);
wbcs13 = vec1'*vec3/(sqrt(sum(vec1.*vec1))*sqrt(sum(vec3.*vec3)));
[r13,p] = corrcoef(vec1,vec3);
wbcs14 = vec1'*vec4/(sqrt(sum(vec1.*vec1))*sqrt(sum(vec4.*vec4)));
[r14,p] = corrcoef(vec1,vec4);
%
[acos(wbcs12)*(180/pi) r12(1,2)] % 34.0011    0.8660
[acos(wbcs13)*(180/pi) r13(1,2)] % 34.3884   -1.0000
[acos(wbcs14)*(180/pi) r14(1,2)] % 49.7471    0.8660

%% figure of correlation coefficient vs angle

% E-I initialized to -0.2
clear all
seedbase = 25071400;
abase = 0.1;
g = 0.8;
drs = [0 0];
ndim = 40;
ns = 10;
nt = 4000;
nsim = 100;
for k0 = 1
    simseed = setrandoms(seedbase+k0);
    if k0 == 1
        iniPmean = -0.2;
        nd = 2;
        brdmode = 2;
    end
    for k1 = 1
        data.VDs_set{k0}{k1}{1} = NaN(nd,8,nsim); % cuetype1
        data.VDs_set{k0}{k1}{2} = NaN(nd,8,nsim); % cuetype2
        data.wbr{k0}{k1}{1} = NaN(nsim,nt); % r between w&bdc
        data.wbr{k0}{k1}{2} = NaN(nsim,nt); % r between wsd&bds
        data.wbc{k0}{k1}{1} = NaN(nsim,nt); % c between w&bdc
        data.wbc{k0}{k1}{2} = NaN(nsim,nt); % c between wsd&bds
        data.meanPs{k0}{k1} = NaN(nsim,nt); % meanPs
        data.ef{k0}{k1} = NaN(nsim,2);
        for ksim = 1:nsim
            fprintf('%d-%d-%d\n',k0,k1,ksim);
            if k1 == 1
                [os,xs,Vs,VDs,ds,w,wsd,bdc,bds,wbcs,wbrs,P,meanPs,ef] = OVRNNRB1c(brdmode,1,abase,g,drs,ndim,ns,nd,nt,[],iniPmean,0);
            end
            data.ef{k0}{k1}(ksim,:) = ef;
            tmp_last_cue1 = find(os(1,:),1,'last');
            tmp_last_cue2 = find(os(2,:),1,'last');
            data.VDs_set{k0}{k1}{1}(:,:,ksim) = VDs(:,tmp_last_cue1-2:tmp_last_cue1+5);
            data.VDs_set{k0}{k1}{2}(:,:,ksim) = VDs(:,tmp_last_cue2-2:tmp_last_cue2+5);
            tmp_cue = find(sum(os(1:2,:),1));
            data.wbr{k0}{k1}{1}(ksim,:) = wbrs(1,tmp_cue);
            data.wbr{k0}{k1}{2}(ksim,:) = wbrs(2,tmp_cue);
            data.wbc{k0}{k1}{1}(ksim,:) = wbcs(1,tmp_cue);
            data.wbc{k0}{k1}{2}(ksim,:) = wbcs(2,tmp_cue);
            data.meanPs{k0}{k1}(ksim,:) = meanPs(tmp_cue);
        end
    end
end
save(['data_run_OVRNNRB1_' num2str(seedbase) '_1_1_add'],'data');

%
for k0 = 1
    for k1 = 1
        OKi{k0}{k1} = find(sum(data.ef{k0}{k1},2) == 0);
    end
end
clear tmplabel
tmplabel{1} = 'BFJ';
tmplabel{2} = 'AEI';
k0 = 1;
k1 = 1;
tmp_ba = 'ba';
tmp_dc = 'dc';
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
    print(F,'-depsc',['Fig13A' tmp_ba(k2)]);
    %
    F = figure;
    A = axes;
    hold on;
    axis([0 nt -10 190]);
    P = plot([0 nt],[0 0],'k:');
    P = plot([0 nt],[180 180],'k:');
    P = plot([0 nt],[90 90],'k:');
    P = plot([0 nt],[45 45],'k-.');
    P = plot([1:nt],mean(acos(data.wbc{k0}{k1}{k2}(OKi{k0}{k1},:))*(180/pi),1)+...
        (std(acos(data.wbc{k0}{k1}{k2}(OKi{k0}{k1},:))*(180/pi),0,1)/sqrt(length(OKi{k0}{k1}))),'k--');
    P = plot([1:nt],mean(acos(data.wbc{k0}{k1}{k2}(OKi{k0}{k1},:))*(180/pi),1)-...
        (std(acos(data.wbc{k0}{k1}{k2}(OKi{k0}{k1},:))*(180/pi),0,1)/sqrt(length(OKi{k0}{k1}))),'k--');
    P = plot([1:nt],mean(acos(data.wbc{k0}{k1}{k2}(OKi{k0}{k1},:))*(180/pi),1),'k');
    set(A,'XTick',[0:1000:nt],'XTickLabel',[],'YTick',[0:45:180],'YTickLabel',[],'FontSize',40);
    print(F,'-depsc',['Fig13A' tmp_dc(k2)]);
end

%  E-I initialized to 0.2
clear all
seedbase = 25071800;
abase = 0.1;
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
    data.VDs_set{k0}{1} = NaN(nd,13,nsim); % cuetype1
    data.VDs_set{k0}{2} = NaN(nd,13,nsim); % cuetype2
    data.wbr{k0}{1} = NaN(nsim,nt); % r between w&bdc
    data.wbr{k0}{2} = NaN(nsim,nt); % r between wsd&bds
    data.wbc{k0}{1} = NaN(nsim,nt); % c between w&bdc
    data.wbc{k0}{2} = NaN(nsim,nt); % c between wsd&bds
    data.meanPs{k0} = NaN(nsim,nt); % meanPs
    data.ef{k0} = NaN(nsim,2);
    for ksim = 1:nsim
        fprintf('%d-%d\n',k0,ksim);
        if k0 == 1
            [os,xs,Vs,VDs,ds,w,wsd,bdc,bds,wbcs,wbrs,P,meanPs,ef] = OVRNNRB1c(brdmode,modeltype,abase,g,drs,ndim,ns,nd,nt,[],0.2,0);
        end
        data.ef{k0}(ksim,:) = ef;
        tmp = find(os(1,:),2,'last'); tmp_last2_cue1 = tmp(1);
        tmp = find(os(2,:),2,'last'); tmp_last2_cue2 = tmp(1);
        data.VDs_set{k0}{1}(:,:,ksim) = VDs(:,tmp_last2_cue1-2:tmp_last2_cue1+10);
        data.VDs_set{k0}{2}(:,:,ksim) = VDs(:,tmp_last2_cue2-2:tmp_last2_cue2+10);
        tmp_cue = find(sum(os(1:2,:),1));
        data.wbr{k0}{1}(ksim,:) = wbrs(1,tmp_cue);
        data.wbr{k0}{2}(ksim,:) = wbrs(2,tmp_cue);
        data.wbc{k0}{1}(ksim,:) = wbcs(1,tmp_cue);
        data.wbc{k0}{2}(ksim,:) = wbcs(2,tmp_cue);
        data.meanPs{k0}(ksim,:) = meanPs(tmp_cue);
    end
end
save(['data_OVRNNRB1_mani_' num2str(seedbase) '_1_add'],'data');

%
clear tmplabel
tmplabel{1} = 'CGK';
tmplabel{2} = 'BFJ';
k0 = 1;
tmp_ba = 'ba';
tmp_dc = 'dc';
for k2 = 1:2
    %
    F = figure;
    A = axes;
    hold on;
    axis([0 nt -0.5 0.8]);
    P = plot([0 nt],[0 0],'k:');
    [m,s] = meansemNaNomit(data.wbr{k0}{k2});
    P = plot([1:nt],m+s,'k--');
    P = plot([1:nt],m-s,'k--');
    P = plot([1:nt],m,'k');
    set(A,'XTick',[0:1000:nt],'XTickLabel',[],'YTick',[-0.4:0.2:0.8],'YTickLabel',[],'FontSize',40);
    print(F,'-depsc',['Fig13B' tmp_ba(k2)]);
    %
    F = figure;
    A = axes;
    hold on;
    axis([0 nt -10 190]);
    P = plot([0 nt],[0 0],'k:');
    P = plot([0 nt],[180 180],'k:');
    P = plot([0 nt],[90 90],'k:');
    P = plot([0 nt],[45 45],'k-.');
    [m,s] = meansemNaNomit(acos(data.wbc{k0}{k2})*(180/pi));
    P = plot([1:nt],m+s,'k--');
    P = plot([1:nt],m-s,'k--');
    P = plot([1:nt],m,'k');
    set(A,'XTick',[0:1000:nt],'XTickLabel',[],'YTick',[0:45:180],'YTickLabel',[],'FontSize',40);
    print(F,'-depsc',['Fig13B' tmp_dc(k2)]);
end

%% figure for wsd*w elements

%
clear all
seedbase = 25071400;
abase = 0.1;
g = 0.8;
drs = [0 0];
ndim = 40;
ns = 10;
nt = 4000;
nsim = 100;
for k0 = 1
    simseed = setrandoms(seedbase+k0);
    if k0 == 1
        iniPmean = -0.2;
        nd = 2;
        brdmode = 2;
    end
    for k1 = 1
        data.wsdw{k0}{k1}{1} = NaN(ndim*nd,nsim); % at 250th trial
        data.wsdw{k0}{k1}{2} = NaN(ndim*nd,nsim); % at 1000th trial
        data.wsdw{k0}{k1}{3} = NaN(ndim*nd,nsim); % at 4000th trial
        data.VDs_set{k0}{k1}{1} = NaN(nd,8,nsim); % cuetype1
        data.VDs_set{k0}{k1}{2} = NaN(nd,8,nsim); % cuetype2
        data.wbr{k0}{k1}{1} = NaN(nsim,nt); % r between w&bdc
        data.wbr{k0}{k1}{2} = NaN(nsim,nt); % r between wsd&bds
        data.wbc{k0}{k1}{1} = NaN(nsim,nt); % c between w&bdc
        data.wbc{k0}{k1}{2} = NaN(nsim,nt); % c between wsd&bds
        data.meanPs{k0}{k1} = NaN(nsim,nt); % meanPs
        data.ef{k0}{k1} = NaN(nsim,2);
        for ksim = 1:nsim
            fprintf('%d-%d-%d\n',k0,k1,ksim);
            if k1 == 1
                [os,xs,Vs,VDs,ds,w,wsd,w250,wsd250,w1000,wsd1000,bdc,bds,wbcs,wbrs,P,meanPs,ef] = ...
                    OVRNNRB1wdev(brdmode,1,abase,g,drs,ndim,ns,nd,nt,[],iniPmean,0);
            end
            data.ef{k0}{k1}(ksim,:) = ef;
            data.wsdw{k0}{k1}{1}(:,ksim) = reshape((wsd250*w250)',ndim*nd,1);
            data.wsdw{k0}{k1}{2}(:,ksim) = reshape((wsd1000*w1000)',ndim*nd,1);
            data.wsdw{k0}{k1}{3}(:,ksim) = reshape((wsd*w)',ndim*nd,1);
            tmp_last_cue1 = find(os(1,:),1,'last');
            tmp_last_cue2 = find(os(2,:),1,'last');
            data.VDs_set{k0}{k1}{1}(:,:,ksim) = VDs(:,tmp_last_cue1-2:tmp_last_cue1+5);
            data.VDs_set{k0}{k1}{2}(:,:,ksim) = VDs(:,tmp_last_cue2-2:tmp_last_cue2+5);
            tmp_cue = find(sum(os(1:2,:),1));
            data.wbr{k0}{k1}{1}(ksim,:) = wbrs(1,tmp_cue);
            data.wbr{k0}{k1}{2}(ksim,:) = wbrs(2,tmp_cue);
            data.wbc{k0}{k1}{1}(ksim,:) = wbcs(1,tmp_cue);
            data.wbc{k0}{k1}{2}(ksim,:) = wbcs(2,tmp_cue);
            data.meanPs{k0}{k1}(ksim,:) = meanPs(tmp_cue);
        end
    end
end
save(['data_run_OVRNNRB1wdev_' num2str(seedbase) '_1_1'],'data');

%
load(['data_run_OVRNNRB1wdev_' num2str(seedbase) '_1_1'])
for k2 = 1:3
    data.wsdw_sorted{1}{1}{k2} = NaN(ndim*nd,nsim);
    for ksim = 1:nsim
        data.wsdw_sorted{1}{1}{k2}(:,ksim) = sort(data.wsdw{1}{1}{k2}(:,ksim),'descend');
    end
end
save(['data_run_OVRNNRB1wdev_' num2str(seedbase) '_1_1'],'data');
%
for k0 = 1
    for k1 = 1
        OKi{k0}{k1} = find(sum(data.ef{k0}{k1},2) == 0);
    end
end
%
F = figure;
A = axes;
hold on;
axis([0 ndim*nd+1 -0.1 1.3]);
P = plot([0 ndim*nd+1],[0 0],'k:');
for k2 = [1 3]
    P = plot([1:ndim*nd],mean(data.wsdw_sorted{1}{1}{k2},2)+(std(data.wsdw_sorted{1}{1}{k2},0,2)/sqrt(length(OKi{1}{1}))),'k--');
    set(P,'Color',3/4-[1 1 1]*(k2/4));
    P = plot([1:ndim*nd],mean(data.wsdw_sorted{1}{1}{k2},2)-(std(data.wsdw_sorted{1}{1}{k2},0,2)/sqrt(length(OKi{1}{1}))),'k--');
    set(P,'Color',3/4-[1 1 1]*(k2/4));
    P = plot([1:ndim*nd],mean(data.wsdw_sorted{1}{1}{k2},2),'k');
    set(P,'Color',3/4-[1 1 1]*(k2/4));
end
set(A,'PlotBoxAspectRatio',[3 1 1],'XTick',[10:10:80],'XTickLabel',[],'YTick',[0:0.2:1.2],'YTickLabel',[],'FontSize',40);
print(F,'-depsc','Fig13C');
