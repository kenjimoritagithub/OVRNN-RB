function [os,xs,Vs,VDs,ds,w,wsd,w250,wsd250,w1000,wsd1000,bdc,bds,wbcs,wbrs,P,meanPs,ef] = OVRNNRB1wdev(brdmode,modeltype,abase,g,drs,ndim,ns,nd,nt,P,iniPmean,plotyn)

% OVRNNRB1wdev : code for examining the development of the weights
%   brdmode: 1:general, 2:two DA units receiving exclusively from two rewards, 3:brdmode 2 + another DA unit receiving evenly from two rewards
%   modeltype: 1:oVRNNrf-bio, 2:untrained RNN
%   abase: learning rate base, e.g., 0.1
%   g: time discount factor, e.g., 0.8
%   drs: decay rate for [cortico-striatal, striato-dopamine] weight per time-step, e.g., [0 0], [0.0002, 0.0002]
%   ndim: number of RNN units, e.g., 40
%   ns: number of striatal units, e.g., 10
%   nd: number of DA units, e.g., 5
%   nt: number of trials, e.g., 4000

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
bdc = rand(ndim,nd)/nd; % fixed random connections from dopamine neurons to RNN units
bds = rand(ns,nd)/nd; % fixed random connections from dopamine neurons to striatal neurons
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
tmpc251t = find(sum(cue,1),251,'first'); cue251time = tmpc251t(end); % time-step of cue at 251st trial
tmpc1001t = find(sum(cue,1),1001,'first'); cue1001time = tmpc1001t(end); % time-step of cue at 1001st trial
tmax = 4*nt + sum(ITIs);
Vs = NaN(ns,tmax);
VDs = NaN(nd,tmax);
ds = NaN(nd,tmax);
Vs(:,1) = zeros(ns,1);
xs = NaN(ndim,tmax);
xs(:,1) = rand(ndim,1);
wbcs = NaN(2,tmax); % cosine similarity of [w&bdc; wsd&bds]
wbrs = NaN(2,tmax); % correlation coefficient of [w&bdc; wsd&bds]
meanPs = NaN(1,tmax); % time-development of mean(mean(P))
meanPs(1) = mean(mean(P));
for t = 2:tmax
    vec1 = reshape((wsd*w)',nd*ndim,1);
    vec2 = reshape(bdc,nd*ndim,1);
    wbcs(1,t) = vec1'*vec2/(sqrt(sum(vec1.*vec1))*sqrt(sum(vec2.*vec2)));
    [r,p] = corrcoef(vec1,vec2); wbrs(1,t) = r(1,2);
    vec1 = reshape(wsd',nd*ns,1);
    vec2 = reshape(bds,nd*ns,1);
    wbcs(2,t) = vec1'*vec2/(sqrt(sum(vec1.*vec1))*sqrt(sum(vec2.*vec2)));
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
    if t == cue251time - 1
        w250 = w;
        wsd250 = wsd;
    elseif t == cue1001time - 1
        w1000 = w;
        wsd1000 = wsd;
    end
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
    subplot(6,1,3); hold on; plot([1:tmax],wbrs(1,:)); plot(tmax*1.1+[1:tmax],acos(wbcs(1,:))*(180/pi)/180);
    subplot(6,1,4); hold on; plot([1:tmax],wbrs(2,:)); plot(tmax*1.1+[1:tmax],acos(wbcs(2,:))*(180/pi)/180);
    subplot(6,1,5); hold on; plot([1:ns],bds(:,1),'r'); plot([1:ns],wsd(1,:),'b'); plot([ns+1:2*ns],bds(:,2),'m'); plot([ns+1:2*ns],wsd(2,:),'c');
    subplot(6,1,6); hold on; plot([1:tmax],meanPs);
end
