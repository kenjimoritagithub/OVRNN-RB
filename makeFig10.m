% makeFig10

%% conduct simulations
clear all
seedbase = 25112900;
iniPmean_set = [-0.2 0.2];
abase = 0.1;
g = 0.8;
drs = [0 0];
rewp = 2/3;
ndim = 40;
ns = 10;
nd = 2;
brdmode = 2;
modeltype = 1;
nt = 4000;
nsim = 100;
for k0 = 1:2
    simseed = setrandoms(seedbase+k0);
    iniPmean = iniPmean_set(k0);
    data.VDs_set{k0}{1}{1} = NaN(nd,13,nsim); % cuetype1 rewarded
    data.VDs_set{k0}{1}{2} = NaN(nd,13,nsim); % cuetype1 not rewarded
    data.VDs_set{k0}{1}{3} = NaN(nd,13,nsim); % cuetype1 all (rewarded or not rewarded)
    data.VDs_set{k0}{2}{1} = NaN(nd,13,nsim); % cuetype2 rewarded
    data.VDs_set{k0}{2}{2} = NaN(nd,13,nsim); % cuetype2 not rewarded
    data.VDs_set{k0}{2}{3} = NaN(nd,13,nsim); % cuetype2 all (rewarded or not rewarded)
    data.CDtoS_mean{k0} = NaN(2,nsim);
    data.CDtoS_set{k0}{1}{1} = NaN(2,13,nsim); % cuetype1 rewarded
    data.CDtoS_set{k0}{1}{2} = NaN(2,13,nsim); % cuetype1 not rewarded
    data.CDtoS_set{k0}{1}{3} = NaN(2,13,nsim); % cuetype1 all (rewarded or not rewarded)
    data.CDtoS_set{k0}{2}{1} = NaN(2,13,nsim); % cuetype2 rewarded
    data.CDtoS_set{k0}{2}{2} = NaN(2,13,nsim); % cuetype2 not rewarded
    data.CDtoS_set{k0}{2}{3} = NaN(2,13,nsim); % cuetype2 all (rewarded or not rewarded)
    data.wbr{k0}{1} = NaN(nsim,nt); % r between w&bdc
    data.wbr{k0}{2} = NaN(nsim,nt); % r between wsd&bds
    data.meanPs{k0} = NaN(nsim,nt); % meanPs
    data.ef{k0} = NaN(nsim,2);
    for ksim = 1:nsim
        fprintf('%d-%d\n',k0,ksim);
        [os,xs,Vs,VDs,ds,w,wsd,bdc,bds,wbrs,P,meanPs,CDtoS,ef] = OVRNNRB1probrew(brdmode,modeltype,abase,g,drs,rewp,ndim,ns,nd,nt,[],iniPmean,0);
        data.ef{k0}(ksim,:) = ef;
        tmp = find(os(1,:).*[os(3,4:end) 0 0 0],2,'last'); tmp_last2_cue1rew = tmp(1);
        tmp = find(os(1,:).*[(1-os(3,4:end)) 0 0 0],2,'last'); tmp_last2_cue1nor = tmp(1);
        tmp = find(os(1,:),2,'last'); tmp_last2_cue1all = tmp(1);
        tmp = find(os(2,:).*[os(4,4:end) 0 0 0],2,'last'); tmp_last2_cue2rew = tmp(1);
        tmp = find(os(2,:).*[(1-os(4,4:end)) 0 0 0],2,'last'); tmp_last2_cue2nor = tmp(1);
        tmp = find(os(2,:),2,'last'); tmp_last2_cue2all = tmp(1);
        data.VDs_set{k0}{1}{1}(:,:,ksim) = VDs(:,tmp_last2_cue1rew-2:tmp_last2_cue1rew+10);
        data.VDs_set{k0}{1}{2}(:,:,ksim) = VDs(:,tmp_last2_cue1nor-2:tmp_last2_cue1nor+10);
        data.VDs_set{k0}{1}{3}(:,:,ksim) = VDs(:,tmp_last2_cue1all-2:tmp_last2_cue1all+10);
        data.VDs_set{k0}{2}{1}(:,:,ksim) = VDs(:,tmp_last2_cue2rew-2:tmp_last2_cue2rew+10);
        data.VDs_set{k0}{2}{2}(:,:,ksim) = VDs(:,tmp_last2_cue2nor-2:tmp_last2_cue2nor+10);
        data.VDs_set{k0}{2}{3}(:,:,ksim) = VDs(:,tmp_last2_cue2all-2:tmp_last2_cue2all+10);
        tmp = find(sum(os(1:2,:),1),100,'last'); data.CDtoS_mean{k0}(:,ksim) = mean(CDtoS(:,tmp(1):end),2); % average over the last 100 trials
        data.CDtoS_set{k0}{1}{1}(:,:,ksim) = CDtoS(:,tmp_last2_cue1rew-2:tmp_last2_cue1rew+10) - data.CDtoS_mean{k0}(:,ksim)*ones(1,13);
        data.CDtoS_set{k0}{1}{2}(:,:,ksim) = CDtoS(:,tmp_last2_cue1nor-2:tmp_last2_cue1nor+10) - data.CDtoS_mean{k0}(:,ksim)*ones(1,13);
        data.CDtoS_set{k0}{1}{3}(:,:,ksim) = CDtoS(:,tmp_last2_cue1all-2:tmp_last2_cue1all+10) - data.CDtoS_mean{k0}(:,ksim)*ones(1,13);
        data.CDtoS_set{k0}{2}{1}(:,:,ksim) = CDtoS(:,tmp_last2_cue2rew-2:tmp_last2_cue2rew+10) - data.CDtoS_mean{k0}(:,ksim)*ones(1,13);
        data.CDtoS_set{k0}{2}{2}(:,:,ksim) = CDtoS(:,tmp_last2_cue2nor-2:tmp_last2_cue2nor+10) - data.CDtoS_mean{k0}(:,ksim)*ones(1,13);
        data.CDtoS_set{k0}{2}{3}(:,:,ksim) = CDtoS(:,tmp_last2_cue2all-2:tmp_last2_cue2all+10) - data.CDtoS_mean{k0}(:,ksim)*ones(1,13);
        tmp_cue = find(sum(os(1:2,:),1));
        data.wbr{k0}{1}(ksim,:) = wbrs(1,tmp_cue);
        data.wbr{k0}{2}(ksim,:) = wbrs(2,tmp_cue);
        data.meanPs{k0}(ksim,:) = meanPs(tmp_cue);
    end
end
save(['data_OVRNNRB1probrew_' num2str(seedbase)],'data');

%% make figures

%
load data_OVRNNRB1probrew_25112900
tmpcol = 'rb';
tmp_CF = 'CF';
nsim = 100;
for k0 = 1:2
    for k1 = 1:2 % cuetype
        for k2 = 1:2 % rewarded or not-rewarded
            F = figure;
            A = axes;
            hold on;
            if k0 == 1
                axis([-2 10 -0.2 1]);
            elseif k0 == 2
                axis([-2 10 -0.5 4]);
            end
            P = plot([-2 10],[0 0],'k:');
            for k3 = 1:2 % DA units
                P = errorbar([-2:10],mean(data.VDs_set{k0}{k1}{k2}(k3,:,:),3),std(data.VDs_set{k0}{k1}{k2}(k3,:,:),0,3)/sqrt(nsim),[tmpcol(k3) '--']);
                P = plot([-2:10],mean(data.VDs_set{k0}{k1}{k2}(k3,:,:),3),tmpcol(k3));
            end
            if k0 == 1
                set(A,'XTick',[-2:10],'XTickLabel',[-2:10],'YTick',[-0.2:0.2:1],'YTickLabel',[-0.2:0.2:1],'FontSize',40);
            elseif k0 == 2
                set(A,'XTick',[-2:10],'XTickLabel',[-2:10],'YTick',[-0.5:0.5:4],'YTickLabel',[-0.5:0.5:4],'FontSize',40);
            end
            print(F,'-depsc',['Fig10' tmp_CF(k0) '_' num2str(k1) '_' num2str(k2)]);
        end
    end
end
%
tmp_DG = 'DG';
for k0 = 1:2
    for k2 = 1:2 % rewarded or not-rewarded
        tmp_CtoS{k0}{k2} = (data.CDtoS_set{k0}{1}{k2}(1,:,:) + data.CDtoS_set{k0}{2}{k2}(1,:,:))/2; % average of cuetype 1 and 2
        tmp_DtoS{k0}{k2} = (data.CDtoS_set{k0}{1}{k2}(2,:,:) + data.CDtoS_set{k0}{2}{k2}(2,:,:))/2; % average of cuetype 1 and 2
        tmp_CDtoS{k0}{k2} = (sum(data.CDtoS_set{k0}{1}{k2}(:,:,:),1) + sum(data.CDtoS_set{k0}{2}{k2}(:,:,:),1))/2; % average of cuetype 1 and 2
        F = figure;
        A = axes;
        hold on;
        axis([-2 10 -4 3]);
        P = fill([0.6 3.4 3.4 0.6],[-4 -4 3 3],1-0.2*[0 0 1],'EdgeColor','none');
        P = fill([3.6 4.4 4.4 3.6],[-4 -4 3 3],1-0.2*[0.5 0 1],'EdgeColor','none');
        P = fill([4.6 5.4 5.4 4.6],[-4 -4 3 3],1-0.2*[1 0 1],'EdgeColor','none');
        P = plot([-2 10],[0 0],'k:');
        P = errorbar([-2:10],mean(tmp_CtoS{k0}{k2},3),std(tmp_CtoS{k0}{k2},0,3)/sqrt(nsim),'c--'); set(P,'Color',[0.5 0 0]);
        P = plot([-2:10],mean(tmp_CtoS{k0}{k2},3),'c'); set(P,'Color',[0.5 0 0]);
        P = errorbar([-2:10],mean(tmp_DtoS{k0}{k2},3),std(tmp_DtoS{k0}{k2},0,3)/sqrt(nsim),'m--'); set(P,'Color',[0.7 0 0.7]);
        P = plot([-2:10],mean(tmp_DtoS{k0}{k2},3),'m'); set(P,'Color',[0.7 0 0.7]);
        P = errorbar([-2:10],mean(tmp_CDtoS{k0}{k2},3),std(tmp_CDtoS{k0}{k2},0,3)/sqrt(nsim),'k--'); P = plot([-2:10],mean(tmp_CDtoS{k0}{k2},3),'k');
        set(A,'XTick',[-2:10],'XTickLabel',[-2:10],'YTick',[-4:1:3],'YTickLabel',[-4:1:3],'FontSize',40);
        print(F,'-depsc',['Fig10' tmp_DG(k0) '_' num2str(k2)]);
    end
end
tmptimes{1} = [4:6];
tmptimes{2} = [7];
tmptimes{3} = [8];
tmp_IJ = 'IJ';
for k1 = 2:3
    tmpbar = NaN(4,2);
    tmpbar(1,1) = mean(mean(tmp_CDtoS{1}{1}(1,tmptimes{k1},:),2),3);
    tmpbar(1,2) = std(mean(tmp_CDtoS{1}{1}(1,tmptimes{k1},:),2),0,3)/sqrt(nsim);
    tmpbar(2,1) = mean(mean(tmp_CDtoS{1}{2}(1,tmptimes{k1},:),2),3);
    tmpbar(2,2) = std(mean(tmp_CDtoS{1}{2}(1,tmptimes{k1},:),2),0,3)/sqrt(nsim);
    tmpbar(3,1) = mean(mean(tmp_CDtoS{2}{1}(1,tmptimes{k1},:),2),3);
    tmpbar(3,2) = std(mean(tmp_CDtoS{2}{1}(1,tmptimes{k1},:),2),0,3)/sqrt(nsim);
    tmpbar(4,1) = mean(mean(tmp_CDtoS{2}{2}(1,tmptimes{k1},:),2),3);
    tmpbar(4,2) = std(mean(tmp_CDtoS{2}{2}(1,tmptimes{k1},:),2),0,3)/sqrt(nsim);
    F = figure;
    A = axes;
    hold on;
    if k1 == 1
        axis([0.5 4.5 -0.2 0.4]);
    else
        axis([0.5 4.5 -1.5 1.5]);
    end
    P = bar(1,tmpbar(1,1)); set(P,'FaceColor',[0 0 1]); shading flat
    P = bar(2,tmpbar(2,1)); set(P,'FaceColor',[0.7 0.7 1]); shading flat
    P = bar(3,tmpbar(3,1)); set(P,'FaceColor',[1 0 0]); shading flat
    P = bar(4,tmpbar(4,1)); set(P,'FaceColor',[1 0.7 0.7]); shading flat
    P = errorbar([1:4],tmpbar(:,1),tmpbar(:,2),'k.');
    if k1 == 1
        set(A,'XTick',[1:4],'XTickLabel',[],'YTick',[-0.2:0.2:0.4],'YTickLabel',[-0.2:0.2:0.4],'FontSize',40);
    else
        set(A,'XTick',[1:4],'XTickLabel',[],'YTick',[-1.5:0.5:1.5],'YTickLabel',[-1.5:0.5:1.5],'FontSize',40);
    end
    print(F,'-depsc',['Fig10' tmp_IJ(k1-1)]);
end
%
for k0 = 1:2
    for k2 = 3 % all
        tmp_CDtoS{k0}{k2} = (sum(data.CDtoS_set{k0}{1}{k2}(:,:,:),1) + sum(data.CDtoS_set{k0}{2}{k2}(:,:,:),1))/2; % average of cuetype 1 and 2
    end
end
tmptimes{1} = [4:6];
tmpbar = NaN(2,2);
tmpbar(1,1) = mean(mean(tmp_CDtoS{1}{3}(1,tmptimes{1},:),2),3);
tmpbar(1,2) = std(mean(tmp_CDtoS{1}{3}(1,tmptimes{1},:),2),0,3)/sqrt(nsim);
tmpbar(2,1) = mean(mean(tmp_CDtoS{2}{3}(1,tmptimes{1},:),2),3);
tmpbar(2,2) = std(mean(tmp_CDtoS{2}{3}(1,tmptimes{1},:),2),0,3)/sqrt(nsim);
F = figure;
A = axes;
hold on;
axis([0.5 4.5 -0.2 0.4]);
P = bar(1.5,tmpbar(1,1)); set(P,'FaceColor',[0.2 0.2 1]); shading flat
P = bar(3.5,tmpbar(2,1)); set(P,'FaceColor',[1 0.2 0.2]); shading flat
P = errorbar([1.5 3.5],tmpbar(:,1),tmpbar(:,2),'k.');
set(A,'XTick',[1.5 3.5],'XTickLabel',[],'YTick',[-0.2:0.2:0.4],'YTickLabel',[-0.2:0.2:0.4],'FontSize',40);
print(F,'-depsc','Fig10H');
%
data_anti = [reshape(mean(tmp_CDtoS{1}{3}(1,tmptimes{1},:),2),nsim,1) reshape(mean(tmp_CDtoS{2}{3}(1,tmptimes{1},:),2),nsim,1)];
data_ouea = [reshape(mean(tmp_CDtoS{1}{1}(1,tmptimes{2},:),2),nsim,1) reshape(mean(tmp_CDtoS{2}{1}(1,tmptimes{2},:),2),nsim,1)];
data_oula = [reshape(mean(tmp_CDtoS{1}{1}(1,tmptimes{3},:),2),nsim,1) reshape(mean(tmp_CDtoS{2}{1}(1,tmptimes{3},:),2),nsim,1)];
cd('C:\Kenji_files\project_rnn2\additions\probrew\MATLAB_codes\stat');
csvwrite('data_anti.csv',data_anti);
csvwrite('data_ouea.csv',data_ouea);
csvwrite('data_oula.csv',data_oula);
% in R
library(exactRankTests)
setwd("C:/Kenji_files/project_rnn2/additions/probrew/MATLAB_codes/stat")
data_anti <- read.csv("data_anti.csv", header=F)
data_ouea <- read.csv("data_ouea.csv", header=F)
data_oula <- read.csv("data_oula.csv", header=F)
data_p <- matrix(0, nrow=3, ncol=1)
data_p[1,1] <- wilcox.exact(x=data_anti[,1],y=data_anti[,2],paired=F)$p.value
data_p[2,1] <- wilcox.exact(x=data_ouea[,1],y=data_ouea[,2],paired=F)$p.value
data_p[3,1] <- wilcox.exact(x=data_oula[,1],y=data_oula[,2],paired=F)$p.value
write.csv(data_p, "data_p.csv")
%
data_p = importdata('data_p.csv'); % 1.0e-14 * [0.2665; 0; 0.0300] -> 2.7*10^-15, <1.0*10^-16, 3.0*10^-16
%
tmp_BE = 'BE';
tmp_32 = '32';
nt = 4000;
for k0 = 1:2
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
        print(F,'-depsc',['Fig10' tmp_BE(k0) '_' tmp_32(k2)]);
    end
end
%
for k0 = 1:2
    F = figure;
    A = axes;
    hold on;
    axis([0 nt -0.6 1]);
    P = plot([0 nt],[0 0],'k:');
    [m,s] = meansemNaNomit(data.meanPs{k0});
    P = plot([1:nt],m+s,'k--');
    P = plot([1:nt],m-s,'k--');
    P = plot([1:nt],m,'k');
    set(A,'XTick',[0:1000:nt],'XTickLabel',[],'YTick',[-0.6:0.2:1],'YTickLabel',[],'FontSize',40);
    print(F,'-depsc',['Fig10' tmp_BE(k0) '_1']);
end

%
mean(data.CDtoS_mean{1},2) % [1.1494; -0.0459] -> 1.1; -0.046
std(data.CDtoS_mean{1},0,2) % [0.4169; 0.0138] -> 0.4; 0.014
mean(data.CDtoS_mean{2},2) % [28.5839; -0.0048] -> 28.6; -0.005
std(data.CDtoS_mean{2},0,2) % [9.8617; 0.0117] -> 9.9; 0.012
%
data_CtoS = [data.CDtoS_mean{1}(1,:)' data.CDtoS_mean{2}(1,:)'];
data_DtoS = [data.CDtoS_mean{1}(2,:)' data.CDtoS_mean{2}(2,:)'];
cd('C:\Kenji_files\project_rnn2\additions\probrew\MATLAB_codes\stat');
csvwrite('data_CtoS.csv',data_CtoS);
csvwrite('data_DtoS.csv',data_DtoS);
% in R
library(exactRankTests)
setwd("C:/Kenji_files/project_rnn2/additions/probrew/MATLAB_codes/stat")
data_CtoS <- read.csv("data_CtoS.csv", header=F)
data_DtoS <- read.csv("data_DtoS.csv", header=F)
data_p_CDtoS <- matrix(0, nrow=2, ncol=1)
data_p_CDtoS[1,1] <- wilcox.exact(x=data_CtoS[,1],y=data_CtoS[,2],paired=F)$p.value
data_p_CDtoS[2,1] <- wilcox.exact(x=data_DtoS[,1],y=data_DtoS[,2],paired=F)$p.value
write.csv(data_p_CDtoS, "data_p_CDtoS.csv")
%
data_p_CDtoS = importdata('data_p_CDtoS.csv'); % [2.6802e-34; 2.1677e-30]
