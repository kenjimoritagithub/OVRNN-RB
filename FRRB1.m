function [os,Vs,VDs,ds,w,wsd,bds,wbrs,ef] = FRRB1(brdmode,abase,g,drs,ndim,ns,nd,nt,wsd,plawsd,spaper,plotyn)

% FRRB1 : model with fixed state representation
%   brdmode: 1:general, 2:two DA units receiving exclusively from two rewards, 3:brdmode 2 + another DA unit receiving evenly from two rewards
%   abase: learning rate base, e.g., 0.1
%   g: time discount factor, e.g., 0.8
%   drs: decay rate for [cortico-striatal, striato-dopamine] weight per time-step, e.g., [0 0], [0.0002, 0.0002]
%   ndim: number of RNN units, e.g., 40
%   ns: number of striatal units, e.g., 10
%   nd: number of DA units, e.g., 5
%   nt: number of trials, e.g., 4000
%   wsd: connections from striatum to dopamine (use an output of OVRNNRB1 or set this to 0 or (when nd==2)1 or -1)
%   plawsd: plasticity(update) of wsd, 1:on, 0:off
%   spaper: [proportion of active unit for each state, baseline persistent activity, proportion of persistently active units], e.g., [0.25 0 0]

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

x_sparse = spaper(1);
base_per = spaper(2);
x_per = spaper(3);
for k1 = 1:2
    x_set{k1} = base_per * ones(ndim,10);
    for k2 = 1:10
        tmp = randperm(ndim-ceil(ndim*x_per));
        x_set{k1}(tmp(1:ceil(ndim*x_sparse)),k2) = base_per + (1-base_per)*rand(ceil(ndim*x_sparse),1);
    end
    x_set{k1}(ndim-ceil(ndim*x_per)+1:end,:) = 1;
end

w = zeros(ns,ndim);
bdc = rand(ndim,nd)/nd; % fixed random connections from dopamine neurons to RNN units
bds = rand(ns,nd)/nd; % fixed random connections from dopamine neurons to striatal neurons
if wsd == 0
    wsd = zeros(nd,ns); % ones(nd,ns)/ns; %rand(nd,ns); % connections from striatum to dopamine neurons
elseif (wsd == 1) && (nd == 2)
    wsd = bds';
elseif (wsd == -1) && (nd == 2)
    wsd = [bds(:,2) bds(:,1)]';
end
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

ef = [0 0]; % exit flag
tmpc101t = find(sum(cue,1),101,'first'); cue101time = tmpc101t(end); % time-step of cue at 101st trial
tmax = 4*nt + sum(ITIs);
Vs = NaN(ns,tmax);
VDs = NaN(nd,tmax);
ds = NaN(nd,tmax);
Vs(:,1) = zeros(ns,1);
xs = NaN(ndim,tmax);
for t = 1:tmax
    if cue(1,t)
        k1 = 1;
        k2 = 1;
    elseif cue(2,t)
        k1 = 2;
        k2 = 1;
    else
        k2 = k2 + 1;
    end
    xs(:,t) = x_set{k1}(:,k2);
end
wbrs = NaN(2,tmax); % correlation coefficient of [w&bdc; wsd&bds]
for t = 2:tmax
    vec1 = reshape((wsd*w)',nd*ndim,1);
    vec2 = reshape(bdc,nd*ndim,1);
    [r,p] = corrcoef(vec1,vec2); wbrs(1,t) = r(1,2);
    vec1 = reshape(wsd',nd*ns,1);
    vec2 = reshape(bds,nd*ns,1);
    [r,p] = corrcoef(vec1,vec2); wbrs(2,t) = r(1,2);
    Vs(:,t) = w * xs(:,t);
    if t >= 3
        VDs(:,t) = wsd * Vs(:,t);
        ds(:,t-1) = brd*rew(:,t-1) + g*wsd*Vs(:,t) - wsd*Vs(:,t-1);
        wnew = max(0, w + (abase/(ndim/12))*(bds*ds(:,t-1))*xs(:,t-1)');
        if plawsd
            wsdnew = max(0, wsd + (abase/(ndim/12))*ds(:,t-1)*Vs(:,t-1)');
        end
        w = wnew;
        if plawsd
            wsd = wsdnew;
        end
    end
    w = w * (1 - drs(1));
    wsd = wsd * (1 - drs(2));
    if (t>=cue101time) && (max(max(w))==0)
        ef(1) = 1;
    end
    if (t>=cue101time) && (max(max(wsd))==0)
        ef(2) = 1;
    end
end
if plotyn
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
    subplot(6,1,5); hold on; plot([1:ns],bds(:,1),'r'); plot([1:ns],wsd(1,:),'b'); plot([ns+1:2*ns],bds(:,2),'m'); plot([ns+1:2*ns],wsd(2,:),'c');
end
