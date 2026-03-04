function [os,xs,Vs,VDs,ds,w,wsd,wsd_seq,bdc,bds,wbrs,P,meanPs,ef] = OVRNNRBdemo(nt,iniPmean,simseed,figyn,anime_name)

% OVRNNRBdemo based on OVRNNRB1s2d2fixed
%   nt: number of trials, e.g., 200
%   iniPmean: initial mean RNN weights
%   simseed: seed for pseudo-random numbers, e.g., 1, []
%   figyn: whether to make animation (1), summary figure (2), still image of the last time-step (3), or none (0)
%   anime_name: name of avi file to save (when figyn==1), when this is [], file is not saved
%
% NB
%   for coloring, activities of striatal units are devided by 3 (while their areas are 3 times larger than the areas of RNN units)
%
% e.g.,
%   simseed = 251225;
%   OVRNNRBdemo(200,-0.2,simseed,1,[]);
%   OVRNNRBdemo(200,-0.2,simseed,1,['Inh_' num2str(simseed)]);
%   OVRNNRBdemo(200,-0.2,simseed,3,['Inh_' num2str(simseed)]);
%   OVRNNRBdemo(200,0.1,simseed,1,[]);
%   OVRNNRBdemo(200,0.1,simseed,1,['Exc_' num2str(simseed)]);
%   OVRNNRBdemo(200,0.1,simseed,3,['Exc_' num2str(simseed)]);
%   OVRNNRBdemo(200,-0.2,simseed,2,[]);
%   OVRNNRBdemo(200,0.1,simseed,2,[]);
%   OVRNNRBdemo(4000,-0.2,simseed,2,[]);
%   OVRNNRBdemo(4000,0.1,simseed,2,[]);

if ~isempty(simseed)
    simseed = setrandoms(simseed);
end
pauset = 0.1;

modeltype = 1;
abase = 0.1;
g = 0.8;
drs = [0 0];
ndim = 40;
P = [];

brdmode = 2;
ns = 2;
nd = 2;

ITIs = NaN(1,nt);
cue = [];
rew = [];
for k = 1:nt
    tmp = randperm(4);
    ITIs(k) = 2 + tmp(1);
    tmp_rand = rand;
    if tmp_rand <= 0.5
        cue = [cue [1;0] zeros(2,3+ITIs(k))];
        rew = [rew zeros(2,3) [1;0] zeros(2,ITIs(k))];
    else
        cue = [cue [0;1] zeros(2,3+ITIs(k))];
        rew = [rew zeros(2,3) [0;1] zeros(2,ITIs(k))];
    end
end
os = [cue; rew]; % observations

if isempty(P)
    P = randn(ndim,ndim+4) + iniPmean; % initialization of the weights on the RNN units (combined A and B)
end
w = zeros(ns,ndim);
wsd = zeros(nd,ns); % ones(nd,ns)/ns; %rand(nd,ns); % connections from striatum to dopamine neurons
wsd_seq = NaN(2,nt); % [mean([wsd(1,1) wsd(2,2)]); mean([wsd(1,2) wsd(2,1)])] at each trial
bdc = rand(ndim,nd)/nd; % fixed random connections from dopamine neurons to RNN units
bds = [0.5 0; 0 0.5]/nd; % fixed random connections from dopamine neurons to striatal neurons
if brdmode == 1
    brd = rand(nd,2); % fixed random connections from the two rewards to dopamine neurons
elseif brdmode == 2
    if nd ~= 2
        error('number of DA units (nd) must be 2 for brdmode=2');
    else
        brd = [1 0; 0 1];
    end
elseif brdmode == 3
    if nd ~= 3
        error('number of DA units (nd) must be 3 for brdmode=3');
    else
        brd = [1 0; 0 1; 0.5 0.5];
    end
else
    error('brdmode must be 1, 2, or 3');
end

% preparation for animation
if (figyn == 1) || (figyn == 3)
    % coordinates of RNN and observation units
    cooRNNO = NaN(ndim+4,2);
    for k = 1:ndim
        cooRNNO(k,:) = [cos((k*2*pi+0.6)/ndim), sin((k*2*pi+0.6)/ndim)];
    end
    cooRNNO(ndim+1,:) = [-0.9 2];
    cooRNNO(ndim+2,:) = [-0.3 2];
    cooRNNO(ndim+3,:) = [0.3 2];
    cooRNNO(ndim+4,:) = [0.9 2];
    % coorinates of striatal units
    cooStr = NaN(ns,2);
    for k = 1:ns
        cooStr(k,:) = [-0.8+(k-1)*(1.6/(ns-1)), -2];
    end
    % coordinates of dopamine units
    cooDA = NaN(nd,2);
    for k = 1:nd
        cooDA(k,:) = [-0.5+(k-1)*(1/(nd-1)), -3];
    end
    %
    F = figure;
    A = axes;
    hold on;
    set(F,'Position',[65 75 600 780]);
    axis([-1.5 1.5 -3.4 2.4]);
    set(A,'PlotBoxAspectRatio',[1 2 1],'XTick',[],'YTick',[]);
    frame = 0;
end

ef = [0 0]; % exit flag
tmpc101t = find(sum(cue,1),101,'first'); cue101time = tmpc101t(end); % time-step of cue at 101st trial
tmax = 4*nt + sum(ITIs);
Vs = NaN(ns,tmax);
VDs = NaN(nd,tmax);
ds = NaN(nd,tmax);
Vs(:,1) = zeros(ns,1);
xs = NaN(ndim,tmax);
xs(:,1) = rand(ndim,1);
wbrs = NaN(2,tmax); % correlation coefficient of [w&bdc; wsd&bds]
meanPs = NaN(1,tmax); % time-development of mean(mean(P))
meanPs(1) = mean(mean(P));
kt = 1;
wsd_seq(:,kt) = [mean([wsd(1,1) wsd(2,2)]); mean([wsd(1,2) wsd(2,1)])];
for t = 2:tmax
    if sum(cue(:,t)) == 1
        kt = kt + 1;
        wsd_seq(:,kt) = [mean([wsd(1,1) wsd(2,2)]); mean([wsd(1,2) wsd(2,1)])];
    end
    vec1 = reshape((wsd*w)',nd*ndim,1);
    vec2 = reshape(bdc,nd*ndim,1);
    [r,p] = corrcoef(vec1,vec2); wbrs(1,t) = r(1,2);
    vec1 = reshape(wsd',nd*ns,1);
    vec2 = reshape(bds,nd*ns,1);
    [r,p] = corrcoef(vec1,vec2); wbrs(2,t) = r(1,2);
    xs(:,t) = 1./(1 + exp(-P*[xs(:,t-1);os(:,t-1)]));
    Vs(:,t) = w * xs(:,t);
    if t >= 3
        VDs(:,t) = wsd * Vs(:,t);
        ds(:,t-1) = brd*rew(:,t-1) + g*wsd*Vs(:,t) - wsd*Vs(:,t-1);
        wnew = max(0, w + (abase/(ndim/12))*(bds*ds(:,t-1))*xs(:,t-1)');
        wsdnew = max(0, wsd + (abase/(ndim/12))*ds(:,t-1)*Vs(:,t-1)');
        if modeltype == 1
            %P = P + abase*ds(t-1)*(xs(:,t-1).*(1-xs(:,t-1)).*b')*[xs(:,t-2);os(:,t-2)]';
            y = (xs(:,t-1)<0.5).*xs(:,t-1).*(1-xs(:,t-1)) + (xs(:,t-1)>=0.5)*0.5*0.5;
            P = P + abase*(y.*(bdc*ds(:,t-1)))*[xs(:,t-2);os(:,t-2)]';
        end
        w = wnew;
        wsd = wsdnew;
    end
    meanPs(t) = mean(mean(P));
    w = w * (1 - drs(1));
    wsd = wsd * (1 - drs(2));

    % animation
    if ((figyn == 1) && (t >= 4) && (sum(os(:,t-1)) || sum(rew(:,t-3)))) || ((figyn == 3) && (t == tmax))
        cla(A);
        A = axes;
        hold on;
        %set(F,'Position',[65 75 600 780]);
        axis([-1.5 1.5 -3.4 2.4]);
        set(A,'PlotBoxAspectRatio',[1 2 1],'XTick',[],'YTick',[]);
        PTfixed = text(1.2,1.8,'Trial','FontSize',12,'Color','k');
        PTfixed = text(cooRNNO(ndim+1,1)-0.15,cooRNNO(ndim+1,2)+0.2,'Cue1','FontSize',12,'Color','k');
        PTfixed = text(cooRNNO(ndim+2,1)-0.15,cooRNNO(ndim+2,2)+0.2,'Cue2','FontSize',12,'Color','k');
        PTfixed = text(cooRNNO(ndim+3,1)-0.15,cooRNNO(ndim+3,2)+0.2,'Rew1','FontSize',12,'Color','k');
        PTfixed = text(cooRNNO(ndim+4,1)-0.15,cooRNNO(ndim+4,2)+0.2,'Rew2','FontSize',12,'Color','k');
        PTfixed = text(-0.65,1.3,'Cortical RNN','FontSize',20,'Color','k');
        PTfixed = text(cooStr(1,1)-0.5,cooStr(1,2),'St1','FontSize',20,'Color','k');
        PTfixed = text(cooStr(2,1)+0.15,cooStr(2,2),'St2','FontSize',20,'Color','k');
        PTfixed = text(cooDA(1,1)-0.5,cooDA(1,2),'Dp1','FontSize',20,'Color','k');
        PTfixed = text(cooDA(2,1)+0.15,cooDA(2,2),'Dp2','FontSize',20,'Color','k');
        frame = frame + 1;
        PT = text(1.25,1.6,num2str(kt),'FontSize',20,'Color','k');
        %
        for k1 = 1:ndim
            for k2 = 1:ns
                PW = plot([cooRNNO(k1,1) cooStr(k2,1)], [cooRNNO(k1,2) cooStr(k2,2)]);
                set(PW,'Color',max(0,(1-w(k2,k1)))*[1 1 1],'LineWidth',2);
            end
        end
        %
        for k1 = 1:ns
            for k2 = 1:nd
                PW = plot([cooStr(k1,1) cooDA(k2,1)]-0.05, [cooStr(k1,2) cooDA(k2,2)]);
                set(PW,'Color',max(0,(1-wsd(k2,k1)))*[1 1 1],'LineWidth',2);
            end
        end
        %
        for k = 1:ndim
            PW = plot(cooRNNO(k,1),cooRNNO(k,2),'.');
            set(PW,'MarkerSize',40,'Color',[1 1 1]-xs(k,t-1)*[0 1 1]);
        end
        for k = 1:4
            PW = plot(cooRNNO(ndim+k,1),cooRNNO(ndim+k,2),'.');
            set(PW,'MarkerSize',40,'Color',[1 1 1]-os(k,t-1)*[0 1 1]);
        end
        for k = 1:ns
            PW = plot(cooStr(k,1),cooStr(k,2),'.');
            set(PW,'MarkerSize',40*sqrt(3),'Color',[1 1 1]-min(1,Vs(k,t-1)/3)*[0 1 1]);
        end
        for k = 1:nd
            PW = plot(cooDA(k,1),cooDA(k,2),'.');
            if ds(k,t-1) >= 0
                set(PW,'MarkerSize',40,'Color',[1 1 1]-min(1,ds(k,t-1))*[0 1 1]);
            elseif ds(k,t-1) < 0
                set(PW,'MarkerSize',40,'Color',[1 1 1]-min(1,(-ds(k,t-1)))*[1 1 0]);
            else
                set(PW,'MarkerSize',40,'Color',[1 1 1]);
            end
        end
        %
        pause(pauset);
        drawnow;
        %
        anime(frame) = getframe(gcf);
        %
        if figyn == 3
            print(F,'-depsc',[anime_name '_still']);
        end
    end

    if (t>=cue101time) && (max(max(w))==0)
        ef(1) = 1;
    end
    if (t>=cue101time) && (max(max(wsd))==0)
        ef(2) = 1;
    end
end

if (figyn == 1) && ~isempty(anime_name)
    warning('off')
    video = VideoWriter([anime_name '.mp4'], 'MPEG-4');
    video.FrameRate = 10;
    open(video);
    writeVideo(video, anime)
    close(video);
    warning('on')
end

if figyn == 2
    F = figure;
    A = axes;
    hold on;
    set(F,'Position',[65 75 600 780]);
    subplot(6,1,1); hold on; plot(VDs(1,end-50:end),'r'); plot(VDs(2,end-50:end),'b');
    if nd >= 3
        plot(VDs(3,end-50:end),'g');
    end
    subplot(6,1,2); hold on; plot(cue(1,end-50:end),'r:'); plot(rew(1,end-50:end),'r'); plot(cue(2,end-50:end),'b:'); plot(rew(2,end-50:end),'b');
    subplot(6,1,3); hold on; plot([1:tmax],wbrs(1,:));
    subplot(6,1,4); hold on; plot([1:tmax],wbrs(2,:));
    %subplot(6,1,5); hold on; plot([1:ns],bds(:,1),'r'); plot([1:ns],wsd(1,:),'b'); plot([ns+1:2*ns],bds(:,2),'m'); plot([ns+1:2*ns],wsd(2,:),'c');
    subplot(6,1,5); hold on; plot([1:tmax],meanPs);
    subplot(6,1,6); hold on; plot(wsd_seq(1,:),'r'); plot(wsd_seq(2,:),'b');
end
