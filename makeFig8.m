% makeFig8

%% conduct simulations

%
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
for k0 = 1:3
    simseed = setrandoms(seedbase+k0);
    data.VDs_set{k0}{1} = NaN(nd,13,nsim); % cuetype1
    data.VDs_set{k0}{2} = NaN(nd,13,nsim); % cuetype2
    data.wbr{k0}{1} = NaN(nsim,nt); % r between w&bdc
    data.wbr{k0}{2} = NaN(nsim,nt); % r between wsd&bds
    data.meanPs{k0} = NaN(nsim,nt); % meanPs
    data.ef{k0} = NaN(nsim,2);
    for ksim = 1:nsim
        fprintf('%d-%d\n',k0,ksim);
        if k0 == 1
            [os,xs,Vs,VDs,ds,w,wsd,bdc,bds,wbrs,P,meanPs,ef] = OVRNNRB1(brdmode,modeltype,abase,g,drs,ndim,ns,nd,nt,[],0.2,0);
        elseif k0 == 2
            [os,xs,Vs,VDs,ds,w,wsd,bdc,bds,wbrs,P,meanPs,ef] = OVRNNRB1mani(brdmode,modeltype,abase,g,drs,ndim,ns,nd,nt,[],-0.2,[1 3201 4000 0.0002],0);
        elseif k0 == 3
            [os,xs,Vs,VDs,ds,w,wsd,bdc,bds,wbrs,P,meanPs,ef] = OVRNNRB1mani(brdmode,modeltype,abase,g,drs,ndim,ns,nd,nt,[],-0.2,[2 3201 4000 2],0);
        end
        data.ef{k0}(ksim,:) = ef;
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
save(['data_OVRNNRB1_mani_' num2str(seedbase)],'data');

%% make figures

%
load data_OVRNNRB1_mani_25071800
tmpcol = 'rb';
nsim = 100;
clear tmplabel
tmplabel = 'DHL';
for k0 = 1:3
    for k2 = 1:2 % cuetype
        F = figure;
        A = axes;
        hold on;
        if k0 <= 2
            axis([-2 10 -0.5 4]);
        else
            axis([-2 10 -0.5 1.5]);
        end
        P = plot([-2 10],[0 0],'k:');
        for k3 = 1:2 % DA units
            P = errorbar([-2:10],mean(data.VDs_set{k0}{k2}(k3,:,:),3),std(data.VDs_set{k0}{k2}(k3,:,:),0,3)/sqrt(nsim),[tmpcol(k3) '--']);
            P = plot([-2:10],mean(data.VDs_set{k0}{k2}(k3,:,:),3),tmpcol(k3));
        end
        if k0 <= 2
            set(A,'XTick',[-2:10],'XTickLabel',[-2:10],'YTick',[-0.5:0.5:4],'YTickLabel',[-0.5:0.5:4],'FontSize',40);
        else
            set(A,'XTick',[-2:10],'XTickLabel',[-2:10],'YTick',[-0.5:0.5:1.5],'YTickLabel',[-0.5:0.5:1.5],'FontSize',40);
        end
        print(F,'-depsc',['Fig8' tmplabel(k0) '_' num2str(k2)]);
    end
end
%
nt = 4000;
clear tmplabel
tmplabel{1} = 'CGK';
tmplabel{2} = 'BFJ';
for k0 = 1:3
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
        print(F,'-depsc',['Fig8' tmplabel{k2}(k0)]);
    end
end
%
clear tmplabel
tmplabel = 'AEI';
for k0 = 1:3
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
    print(F,'-depsc',['Fig8' tmplabel(k0)]);
end
