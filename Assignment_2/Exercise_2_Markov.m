clc; clear; close all;

% Exercise 2 - First-order, two-state Markov chain
root = fileparts(mfilename('fullpath'));
data = fullfile(root,'data');
if ~isfolder(data), data = root; end
out = fullfile(root,'results','Exercise_2');
if ~isfolder(out), mkdir(out); end

% TEMP sheet: YEAR, MONTH, DAY, T (oC), TMAX (oC)
D = readmatrix(fullfile(data,'Temp.xls'),'Sheet','TEMP','Range','A2:E613');
assert(size(D,2)==5 && all(isfinite(D(:,[1 2 3 5])),'all'), ...
    'Check the dates and maximum temperatures.');
date = datetime(D(:,1),D(:,2),D(:,3));
[date,ix] = sort(date);
Tmax = D(ix,5);
yr = year(date);
assert(numel(unique(date))==numel(date),'Duplicate dates.');

% Only consecutive calendar days: no September-to-May transitions.
consecutive = days(diff(date))==1;
train = consecutive & yr(1:end-1)>=2003 & yr(2:end)<=2005;
test = consecutive & yr(1:end-1)==2006 & yr(2:end)==2006;
thresholds = [35 37];

for threshold = thresholds
    X = double(Tmax>=threshold); % 0: below threshold; 1: at/above threshold
    today = X(1:end-1); tomorrow = X(2:end);
    N = accumarray([today(train)+1 tomorrow(train)+1],1,[2 2]);
    assert(all(sum(N,2)>0),'A state has no training transitions.');
    P = N./sum(N,2);

    % One-day-ahead forecast using the observed state today.
    prob = P(today(test)+1,2);
    pred = double(prob>=0.5);
    obs = tomorrow(test);
    C = accumarray([obs+1 pred+1],1,[2 2]);
    accuracy = mean(pred==obs);
    fprintf('\nThreshold = %g C\n',threshold);
    fprintf('Training transitions = %d; test transitions = %d\n',sum(train),sum(test));
    disp('Transition counts N (rows: today; columns: tomorrow):'); disp(N);
    disp('Transition probabilities P:'); disp(P);
    disp('Confusion matrix (rows: observed; columns: predicted):'); disp(C);
    fprintf('Accuracy = %.2f %%\n',100*accuracy);

    tag = sprintf('Threshold_%d',threshold);
    writematrix(N,fullfile(out,[tag '_Counts.csv']));
    writematrix(P,fullfile(out,[tag '_Transition.csv']));
    writematrix(C,fullfile(out,[tag '_Confusion.csv']));
    d1 = date(1:end-1); d2 = date(2:end);
    R = table(d1(test),d2(test),today(test),prob,obs,pred, ...
        'VariableNames',{'DateToday','DateTomorrow','StateToday', ...
        'ProbabilityHeatwave','Observed','Predicted'});
    writetable(R,fullfile(out,[tag '_Predictions.csv']));

    f = figure('Name',tag,'Color','w');
    stairs(d2(test),prob,'k','LineWidth',1.2); hold on;
    plot(d2(test),obs,'b.','MarkerSize',10);
    yline(0.5,'--'); ylim([-0.05 1.05]); grid on;
    xlabel('Date (2006)'); ylabel('Probability / observed state');
    title(sprintf('Markov forecast - T_{max} >= %g ^\\circC',threshold));
    legend('Forecast probability','Observed state','Decision threshold', ...
        'Location','best');
    exportgraphics(f,fullfile(out,[tag '_Forecast.png']),'Resolution',300);
end
