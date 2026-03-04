% makeFig9

%% Fig. 9A

%
clear all
seedbase = 25090300;
abase = 0.1;
g = 0.8;
drs = [0 0];
ndim = 40;
ns = 10;
nd = 2;
brdmode = 2;
nt = 200;
nsim = 100;
base_per_set = [0:0.25:0.75];
for k0 = 1:length(base_per_set)
    simseed = setrandoms(seedbase+k0);
    data.VDs_set{k0}{1} = NaN(nd,8,nsim); % cuetype1
    data.VDs_set{k0}{2} = NaN(nd,8,nsim); % cuetype2
    data.wbr{k0}{1} = NaN(nsim,nt); % r between w&bdc
    data.wbr{k0}{2} = NaN(nsim,nt); % r between wsd&bds
    data.ef{k0} = NaN(nsim,2);
    for ksim = 1:nsim
        fprintf('%d-%d\n',k0,ksim);
        [os,Vs,VDs,ds,w,wsd,bds,wbrs,ef] = FRRB1(brdmode,abase,g,drs,ndim,ns,nd,nt,0,1,[0.1 base_per_set(k0) 0],0);
        data.ef{k0}(ksim,:) = ef;
        tmp_last_cue1 = find(os(1,:),1,'last');
        tmp_last_cue2 = find(os(2,:),1,'last');
        data.VDs_set{k0}{1}(:,:,ksim) = VDs(:,tmp_last_cue1-2:tmp_last_cue1+5);
        data.VDs_set{k0}{2}(:,:,ksim) = VDs(:,tmp_last_cue2-2:tmp_last_cue2+5);
        tmp_cue = find(sum(os(1:2,:),1));
        data.wbr{k0}{1}(ksim,:) = wbrs(1,tmp_cue);
        data.wbr{k0}{2}(ksim,:) = wbrs(2,tmp_cue);
    end
end
save(['data_run_FRRB1_1_' num2str(seedbase)],'data');

%
tmp_abcd = 'abcd';
for k0 = 1:length(base_per_set)
    for k2 = 2
        %
        F = figure;
        A = axes;
        hold on;
        axis([0 nt -0.5 1]);
        P = plot([0 nt],[0 0],'k:');
        P = plot([1:nt],mean(data.wbr{k0}{k2},1)+(std(data.wbr{k0}{k2},0,1)/sqrt(nsim)),'k--');
        P = plot([1:nt],mean(data.wbr{k0}{k2},1)-(std(data.wbr{k0}{k2},0,1)/sqrt(nsim)),'k--');
        P = plot([1:nt],mean(data.wbr{k0}{k2},1),'k');
        set(A,'XTick',[0:50:nt],'XTickLabel',[],'YTick',[-0.4:0.2:1],'YTickLabel',[],'FontSize',40);
        print(F,'-depsc',['Fig9A' tmp_abcd(k0)]);
    end
end

%% Fig. 9B-E (except for Fig. 9Cg,h)

%
clear all
seedbase = 25090310;
abase = 0.1;
g = 0.8;
drs = [0 0];
ndim = 40;
ns = 10;
nd = 2;
brdmode = 2;
nt = 1000;
nsim = 100;
wsd_type_set = [1 -1];
for k0 = 1:length(wsd_type_set)
    simseed = setrandoms(seedbase+k0);
    data.VDs_set{k0}{1}{1} = NaN(nd,8,nsim); % 200th, cuetype1
    data.VDs_set{k0}{1}{2} = NaN(nd,8,nsim); % 200th, cuetype2
    data.Vs_set{k0}{1}{1} = NaN(ns,8,nsim); % 200th, cuetype1
    data.Vs_set{k0}{1}{2} = NaN(ns,8,nsim); % 200th, cuetype2
    data.VDs_set{k0}{2}{1} = NaN(nd,8,nsim); % 400th, cuetype1
    data.VDs_set{k0}{2}{2} = NaN(nd,8,nsim); % 400th, cuetype2
    data.Vs_set{k0}{2}{1} = NaN(ns,8,nsim); % 400th, cuetype1
    data.Vs_set{k0}{2}{2} = NaN(ns,8,nsim); % 400th, cuetype2
    data.VDs_set{k0}{3}{1} = NaN(nd,8,nsim); % last, cuetype1
    data.VDs_set{k0}{3}{2} = NaN(nd,8,nsim); % last, cuetype2
    data.Vs_set{k0}{3}{1} = NaN(ns,8,nsim); % last, cuetype1
    data.Vs_set{k0}{3}{2} = NaN(ns,8,nsim); % last, cuetype2
    data.wbr{k0}{1} = NaN(nsim,nt); % r between w&bdc
    data.wbr{k0}{2} = NaN(nsim,nt); % r between wsd&bds
    data.ef{k0} = NaN(nsim,2);
    data.bds_set{k0} = NaN(ns,nd,nsim);
    data.wsd_set{k0} = NaN(nd,ns,nsim);
    for ksim = 1:nsim
        fprintf('%d-%d\n',k0,ksim);
        [os,Vs,VDs,ds,w,wsd,bds,wbrs,ef] = FRRB1(brdmode,abase,g,drs,ndim,ns,nd,nt,wsd_type_set(k0),0,[0.1 0 0],0);
        data.bds_set{k0}(:,:,ksim) = bds;
        data.wsd_set{k0}(:,:,ksim) = wsd;
        data.ef{k0}(ksim,:) = ef;
        tmp = find(sum(os(1:2,:),1),201,'first'); tmp_201th_cue = tmp(end);
        tmp_200th_cue1 = find(os(1,1:tmp_201th_cue-1),1,'last');
        tmp_200th_cue2 = find(os(2,1:tmp_201th_cue-1),1,'last');
        data.VDs_set{k0}{1}{1}(:,:,ksim) = VDs(:,tmp_200th_cue1-2:tmp_200th_cue1+5);
        data.VDs_set{k0}{1}{2}(:,:,ksim) = VDs(:,tmp_200th_cue2-2:tmp_200th_cue2+5);
        data.Vs_set{k0}{1}{1}(:,:,ksim) = Vs(:,tmp_200th_cue1-2:tmp_200th_cue1+5);
        data.Vs_set{k0}{1}{2}(:,:,ksim) = Vs(:,tmp_200th_cue2-2:tmp_200th_cue2+5);
        tmp = find(sum(os(1:2,:),1),401,'first'); tmp_401th_cue = tmp(end);
        tmp_400th_cue1 = find(os(1,1:tmp_401th_cue-1),1,'last');
        tmp_400th_cue2 = find(os(2,1:tmp_401th_cue-1),1,'last');
        data.VDs_set{k0}{2}{1}(:,:,ksim) = VDs(:,tmp_400th_cue1-2:tmp_400th_cue1+5);
        data.VDs_set{k0}{2}{2}(:,:,ksim) = VDs(:,tmp_400th_cue2-2:tmp_400th_cue2+5);
        data.Vs_set{k0}{2}{1}(:,:,ksim) = Vs(:,tmp_400th_cue1-2:tmp_400th_cue1+5);
        data.Vs_set{k0}{2}{2}(:,:,ksim) = Vs(:,tmp_400th_cue2-2:tmp_400th_cue2+5);
        tmp_last_cue1 = find(os(1,:),1,'last');
        tmp_last_cue2 = find(os(2,:),1,'last');
        data.VDs_set{k0}{3}{1}(:,:,ksim) = VDs(:,tmp_last_cue1-2:tmp_last_cue1+5);
        data.VDs_set{k0}{3}{2}(:,:,ksim) = VDs(:,tmp_last_cue2-2:tmp_last_cue2+5);
        data.Vs_set{k0}{3}{1}(:,:,ksim) = Vs(:,tmp_last_cue1-2:tmp_last_cue1+5);
        data.Vs_set{k0}{3}{2}(:,:,ksim) = Vs(:,tmp_last_cue2-2:tmp_last_cue2+5);
        tmp_cue = find(sum(os(1:2,:),1));
        data.wbr{k0}{1}(ksim,:) = wbrs(1,tmp_cue);
        data.wbr{k0}{2}(ksim,:) = wbrs(2,tmp_cue);
    end
end
save(['data_run_FRRB1_2_' num2str(seedbase) '_corrected'],'data');

%
tmpcol = 'rb';
tmp_BC = 'BC';
tmp_abcdef = ['ab';'cd';'ef'];
for k0 = 1:length(wsd_type_set)
    for k1 = 1:3 % 200th, 400th, and last
        for k2 = 1:2 % cuetype
            F = figure;
            A = axes;
            hold on;
            axis([-2 5 -0.5 1.5]);
            if (k0==2) && (k1==2)
                axis([-2 5 -0.5 2]);
            elseif (k0==2) && (k1==3)
                axis([-2 5 -0.5 8.5]);
            end
            P = plot([-2 5],[0 0],'k:');
            for k3 = 1:2 % DA units
                P = errorbar([-2:5],mean(data.VDs_set{k0}{k1}{k2}(k3,:,:),3),...
                    std(data.VDs_set{k0}{k1}{k2}(k3,:,:),0,3)/sqrt(nsim),[tmpcol(k3) '--']);
                P = plot([-2:5],mean(data.VDs_set{k0}{k1}{k2}(k3,:,:),3),tmpcol(k3));
            end
            tmp_mean_VDs = (data.VDs_set{k0}{k1}{k2}(1,:,:) + data.VDs_set{k0}{k1}{k2}(2,:,:))/2;
            P = errorbar([-2:5],mean(tmp_mean_VDs(1,:,:),3),std(tmp_mean_VDs(1,:,:),0,3)/sqrt(nsim),'k--');
                P = plot([-2:5],mean(tmp_mean_VDs(1,:,:),3),'k');
            set(A,'XTick',[-2:5],'XTickLabel',[-2:5],'YTick',[-0.5:0.5:1.5],'YTickLabel',[-0.5:0.5:1.5],'FontSize',40);
            if (k0==2) && (k1==2)
                set(A,'XTick',[-2:5],'XTickLabel',[-2:5],'YTick',[-0.5:0.5:2],'YTickLabel',[-0.5:0.5:2],'FontSize',40);
            elseif (k0==2) && (k1==3)
                set(A,'XTick',[-2:5],'XTickLabel',[-2:5],'YTick',[0:1:8],'YTickLabel',[0:1:8],'FontSize',40);
            end
            print(F,'-depsc',['Fig9' tmp_BC(k0) tmp_abcdef(k1,k2)]);
        end
    end
end
%
rewmod = [1 -0.5; -0.5 1]; % reward modulation
tmp_DE = 'DE';
tmp_abcd = ['ab';'cd'];
k1 = 1; % 200th
for kk = 1:2
    for k0 = 1:length(wsd_type_set)
        for k2 = 1:2 % cuetype
            Dps = NaN(2,8,nsim);
            for ksim = 1:nsim
                tmp_Vs_mod = 1 + (data.bds_set{k0}(:,:,ksim)*nd) * rewmod(kk,:)'; % bds = rand(ns,nd)/nd, nd*rewmod:[2 -1] or [-1 2] as in the Methods
                tmp_modVs = diag(tmp_Vs_mod) * data.Vs_set{k0}{k1}{k2}(:,:,ksim);
                Dps(:,:,ksim) = data.wsd_set{k0}(:,:,ksim) * tmp_modVs;
            end
            F = figure;
            A = axes;
            hold on;
            axis([-2 5 -0.5 1.7]);
            P = plot([-2 5],[0 0],'k:');
            Dpmean{kk}{k0}{k2} = (Dps(1,:,:) + Dps(2,:,:))/2;
            P = errorbar([-2:5],mean(Dps(1,:,:),3),std(Dps(1,:,:),0,3)/sqrt(nsim),'r--');
            P = plot([-2:5],mean(Dps(1,:,:),3),'r');
            P = errorbar([-2:5],mean(Dps(2,:,:),3),std(Dps(2,:,:),0,3)/sqrt(nsim),'b--');
            P = plot([-2:5],mean(Dps(2,:,:),3),'b');
            %P = errorbar([-2:5],mean(Dpmean{kk}{k0}{k2},3),std(Dpmean{kk}{k0}{k2},0,3)/sqrt(nsim),'k--');
            %P = plot([-2:5],mean(Dpmean{kk}{k0}{k2},3),'k');
            set(A,'XTick',[-2:5],'XTickLabel',[-2:5],'YTick',[-0.5:0.5:1.5],'YTickLabel',[-0.5:0.5:1.5],'FontSize',40);
            print(F,'-depsc',['Fig9' tmp_DE(k0) tmp_abcd(kk,k2)]);
        end
    end
end

%% Fig. 9Cg,h

%
clear all
seedbase = 25122610;
abase = 0.1;
g = 0.8;
drs = [0 0];
ndim = 40;
ns = 10;
nd = 2;
brdmode = 2;
nt = 1000;
nsim = 1000;
wsd_type_set = [1 -1];
for k0 = 2 %1:length(wsd_type_set)
    simseed = setrandoms(seedbase+k0);
    data.VDs_set{k0}{1}{1} = NaN(nd,8,nsim); % 100th, cuetype1
    data.VDs_set{k0}{1}{2} = NaN(nd,8,nsim); % 100th, cuetype2
    data.Vs_set{k0}{1}{1} = NaN(ns,8,nsim); % 100th, cuetype1
    data.Vs_set{k0}{1}{2} = NaN(ns,8,nsim); % 100th, cuetype2
    data.VDs_set{k0}{2}{1} = NaN(nd,8,nsim); % 200th, cuetype1
    data.VDs_set{k0}{2}{2} = NaN(nd,8,nsim); % 200th, cuetype2
    data.Vs_set{k0}{2}{1} = NaN(ns,8,nsim); % 200th, cuetype1
    data.Vs_set{k0}{2}{2} = NaN(ns,8,nsim); % 200th, cuetype2
    data.VDs_set{k0}{3}{1} = NaN(nd,8,nsim); % last, cuetype1
    data.VDs_set{k0}{3}{2} = NaN(nd,8,nsim); % last, cuetype2
    data.Vs_set{k0}{3}{1} = NaN(ns,8,nsim); % last, cuetype1
    data.Vs_set{k0}{3}{2} = NaN(ns,8,nsim); % last, cuetype2
    data.wbr{k0}{1} = NaN(nsim,nt); % r between w&bdc
    data.wbr{k0}{2} = NaN(nsim,nt); % r between wsd&bds
    data.ef{k0} = NaN(nsim,2);
    data.bds_set{k0} = NaN(ns,nd,nsim);
    data.wsd_set{k0} = NaN(nd,ns,nsim);
    for ksim = 1:nsim
        fprintf('%d-%d\n',k0,ksim);
        [os,Vs,VDs,ds,w,wsd,bds,wbrs,ef] = FRRB1(brdmode,abase,g,drs,ndim,ns,nd,nt,wsd_type_set(k0),0,[0.1 0 0],0);
        data.bds_set{k0}(:,:,ksim) = bds;
        data.wsd_set{k0}(:,:,ksim) = wsd;
        data.ef{k0}(ksim,:) = ef;
        tmp = find(os(1,:),100,'first'); tmp_100th_cue1 = tmp(end);
        tmp = find(os(2,:),100,'first'); tmp_100th_cue2 = tmp(end);
        data.VDs_set{k0}{1}{1}(:,:,ksim) = VDs(:,tmp_100th_cue1-2:tmp_100th_cue1+5);
        data.VDs_set{k0}{1}{2}(:,:,ksim) = VDs(:,tmp_100th_cue2-2:tmp_100th_cue2+5);
        data.Vs_set{k0}{1}{1}(:,:,ksim) = Vs(:,tmp_100th_cue1-2:tmp_100th_cue1+5);
        data.Vs_set{k0}{1}{2}(:,:,ksim) = Vs(:,tmp_100th_cue2-2:tmp_100th_cue2+5);
        tmp = find(os(1,:),200,'first'); tmp_200th_cue1 = tmp(end);
        tmp = find(os(2,:),200,'first'); tmp_200th_cue2 = tmp(end);
        data.VDs_set{k0}{2}{1}(:,:,ksim) = VDs(:,tmp_200th_cue1-2:tmp_200th_cue1+5);
        data.VDs_set{k0}{2}{2}(:,:,ksim) = VDs(:,tmp_200th_cue2-2:tmp_200th_cue2+5);
        data.Vs_set{k0}{2}{1}(:,:,ksim) = Vs(:,tmp_200th_cue1-2:tmp_200th_cue1+5);
        data.Vs_set{k0}{2}{2}(:,:,ksim) = Vs(:,tmp_200th_cue2-2:tmp_200th_cue2+5);
        tmp_last_cue1 = find(os(1,:),1,'last');
        tmp_last_cue2 = find(os(2,:),1,'last');
        data.VDs_set{k0}{3}{1}(:,:,ksim) = VDs(:,tmp_last_cue1-2:tmp_last_cue1+5);
        data.VDs_set{k0}{3}{2}(:,:,ksim) = VDs(:,tmp_last_cue2-2:tmp_last_cue2+5);
        data.Vs_set{k0}{3}{1}(:,:,ksim) = Vs(:,tmp_last_cue1-2:tmp_last_cue1+5);
        data.Vs_set{k0}{3}{2}(:,:,ksim) = Vs(:,tmp_last_cue2-2:tmp_last_cue2+5);
        tmp_cue = find(sum(os(1:2,:),1));
        data.wbr{k0}{1}(ksim,:) = wbrs(1,tmp_cue);
        data.wbr{k0}{2}(ksim,:) = wbrs(2,tmp_cue);
    end
end
save(['data_run_FRRB1_2_sim1000_' num2str(seedbase)],'data');

%
tmpcol = 'rb';
tmp_gh = 'gh';
for k0 = 2 %1:length(wsd_type_set)
    for k1 = 3 %1:3 % 100th, 200th, and last
        for k2 = 1:2 % cuetype
            F = figure;
            A = axes;
            hold on;
            axis([-2 5 -0.5 1.5]);
            if (k0==2) && (k1==2)
                axis([-2 5 -0.5 2]);
            elseif (k0==2) && (k1==3)
                axis([-2 5 -0.5 8.5]);
            end
            P = plot([-2 5],[0 0],'k:');
            for k3 = 1:2 % DA units
                P = errorbar([-2:5],mean(data.VDs_set{k0}{k1}{k2}(k3,:,:),3),...
                    std(data.VDs_set{k0}{k1}{k2}(k3,:,:),0,3)/sqrt(nsim),[tmpcol(k3) '--']);
                P = plot([-2:5],mean(data.VDs_set{k0}{k1}{k2}(k3,:,:),3),tmpcol(k3));
            end
            tmp_mean_VDs = (data.VDs_set{k0}{k1}{k2}(1,:,:) + data.VDs_set{k0}{k1}{k2}(2,:,:))/2;
            P = errorbar([-2:5],mean(tmp_mean_VDs(1,:,:),3),std(tmp_mean_VDs(1,:,:),0,3)/sqrt(nsim),'k--');
                P = plot([-2:5],mean(tmp_mean_VDs(1,:,:),3),'k');
            set(A,'XTick',[-2:5],'XTickLabel',[-2:5],'YTick',[-0.5:0.5:1.5],'YTickLabel',[-0.5:0.5:1.5],'FontSize',40);
            if (k0==2) && (k1==2)
                set(A,'XTick',[-2:5],'XTickLabel',[-2:5],'YTick',[-0.5:0.5:2],'YTickLabel',[-0.5:0.5:2],'FontSize',40);
            elseif (k0==2) && (k1==3)
                set(A,'XTick',[-2:5],'XTickLabel',[-2:5],'YTick',[0:1:8],'YTickLabel',[0:1:8],'FontSize',40);
            end
            print(F,'-depsc',['Fig9C' tmp_gh(k2)]);
        end
    end
end
