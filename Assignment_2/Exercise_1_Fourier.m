clc; clear; close all;

% Exercise 1 - Harmonic analysis of ozone time series
root = fileparts(mfilename('fullpath'));
data = fullfile(root,'data');
if ~isfolder(data), data = root; end
out = fullfile(root,'results','Exercise_1');
if ~isfolder(out), mkdir(out); end

% Aliartos: daily observations, no header
A = readmatrix(fullfile(data,'o3aliartos.csv'));
assert(all(diff(A(:,1)) == 1) && all(isfinite(A(:,2))), ...
    'Check the Aliartos time series.');
yA = A(:,2);

% Likovrisi: year, Julian day, hour (100 to 2400), ozone
L = readmatrix(fullfile(data,'Likovrisi_2001.csv'),'NumHeaderLines',1);
% Use day and hour: the final row has year 2002, day 365, hour 2400.
hourIndex = (L(:,2)-1)*24 + L(:,3)/100;
assert(all(ismember(hourIndex,1:8760)) && ...
    numel(unique(hourIndex)) == numel(hourIndex), 'Check hourly timestamps.');
yL = nan(8760,1);
yL(hourIndex) = L(:,4);
missing = isnan(yL);
fprintf('Aliartos: %d daily observations\n',numel(yA));
fprintf('Likovrisi: %d observed hours, %d missing hours\n', ...
    sum(~missing),sum(missing));
assert(~missing(1) && ~missing(end),'Missing endpoint: check interpolation.');
yL = fillmissing(yL,'linear');

spectrum(yA,'Aliartos','day',out);
spectrum(yL,'Likovrisi','hour',out);

function spectrum(y,name,unit,out)
    % Single-sided harmonic amplitude, as in harmonic_analysis.m
    y = y(:);
    n = length(y);
    k = (1:floor(n/2))';
    omega = 2*pi*k/n;  % radians per sampling interval
    T = n./k;          % days or hours (sampling interval = 1)
    F = fft(y-mean(y));
    C = 2*abs(F(k+1))/n;
    if mod(n,2)==0, C(end)=C(end)/2; end
    R = table(k,omega,T,C,'VariableNames', ...
        {'k','Omega','Period','Amplitude'});
    writetable(R,fullfile(out,[name '_Spectrum.csv']));
    [~,ix] = sort(C,'descend');
    fprintf('\n%s: five largest harmonic amplitudes (%s)\n',name,unit);
    disp(R(ix(1:min(5,numel(ix))),:));

    f = figure('Name',name,'Color','w');
    subplot(2,1,1);
    plot(omega,C,'k','LineWidth',1); grid on;
    xlabel(['Angular frequency (rad/' unit ')']);
    ylabel('Amplitude (\mug/m^3)'); title([name ' - frequency spectrum']);
    subplot(2,1,2);
    semilogx(flipud(T),flipud(C),'k','LineWidth',1); grid on;
    xlabel(['Period (' unit 's)']); ylabel('Amplitude (\mug/m^3)');
    title([name ' - period spectrum (log scale)']);
    exportgraphics(f,fullfile(out,[name '_Spectrum.png']),'Resolution',300);
end
