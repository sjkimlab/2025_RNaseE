%{
---------------------------------------------------------------------------
Author: Yu-Huan Wang (Kim Lab at UIUC) - yuhuanw2@illinois.edu
    Creation date: 8/10/2026
    Last update date: 8/20/2026

Description: This code plots the 1-CDF of squared displacement and performs
multi-population fitting.

---------------------------------------------------------------------------
%}

clear, clc, close all

varPath = 'C:\Users\yuhuanw2\Documents\MATLAB\Lab Data\Track and Cell Variables\';
matrixPath = [ varPath 'Matrix\RNAD\'];
% matrixPath = [ varPath 'Matrix\RNAD\rif\'];
% matrixPath = [ varPath 'Matrix\RNAD\Suc\'];

ssPath = [varPath 'Steps\trackCut\']; % 3 steps per track

load( 'colorRNAD.mat')
saveDate = char(datetime('today', 'Format', 'yyMMdd'));

loadStrain_rnad % input strainList

minTL = 4;
saveFlag = false; % flag for saving the plots

c = 0;  
fitRecord = cell( numel( plotNum), 4); % store cdfFit & gof
fitRec = cell( numel( plotNum), 3); % store fitResults


for i = plotNum
    
    c = c + 1;

    % load Matrix file
    load( [listFile(i).folder '\' listFile(i).name])
    
        index = find( strcmp( string( strainList), strain(3:end)));
        if isempty( index), strainName = strain;
        else, strainName = nameList{ index}; end
    
        index = find( strcmp( string( [colorRNAD{:,1}]), strain(3:end)));
        if isempty( index), color = colorList( c, :);
        else, color = colorRNAD{ index, 2}; end
    
    % load steps file
    ssName = ['Steps ' strain extraName ' ' Date];
    load( [ssPath ssName])
    
    legtxt = sprintf( '%s%s', strainName, extraName);
    legtxt2 = sprintf( '%s%s', strain, extraName);

    % tracksDiff: diff (um^2/s), locErr (nm), alpha, dalpha (um^2/s)
    Diff = tracksDiff(:,1);         LocErr = tracksDiff(:,2);
    Alpha = tracksDiff(:,3);        Dalpha = tracksDiff(:,4);
    meanD = mean( Diff( tracksLength> 12));

    
    sqSteps = steps( stepsMid).^2; % squared displacement [um^2]
    
    gap = round( length( sqSteps)/ 300); % prepare for CDF plotting
    [f, x] = ecdf( sqSteps); idx = [ 2: gap: length(x)-1, length(x)];
    x = x( idx); f = f( idx);  

    goodX = x < max(x)*0.5; % only keep the first half of the data for fitting

    tau = 4* timeStep*meanD; % initial guess

    % getD = @(x) ( x- 4* (meanLocErr/1000)^ 2)/ (4* timeStep);
    getD = @(x) x/ (4* timeStep);

    figure( 'Position', [300*c-200 400 280 320]), hold on % Fig 3
    % figure( 'Position', [300*c-200 400 320 320]), hold on % Fig S6


    % plot 1-CDF 
    scatter( x( goodX), 1-f( goodX), 35, 'o', 'LineWidth', 1.5, 'MarkerEdgeColor', color, ...
        'MarkerEdgeAlpha', 0.5, 'HandleVisibility','off')
    scatter( x( ~goodX), 1-f( ~goodX), 35, 'o', 'LineWidth', 1.5, 'MarkerEdgeColor', color, ...
        'MarkerEdgeAlpha', 0.1, 'HandleVisibility','off')


    % 1. Linear Fit
    % popTxt = '1pop';
    % [cdfFit, gof, fitResult] = fitExpo( x, f, tau, getD);      
    % plot( x, cdfFit(x), 'color', color, 'LineWidth', 2, 'DisplayName', ...
    %     sprintf( 'D=%.3f', fitResult))

    % 2-pop fit
    % popTxt = '2pop';
    % [cdfFit, gof, fitResult] = fit2Expo( x( goodX), f(goodX), tau, getD);
    % plot( x(1:end-2), cdfFit(x(1:end-2)), 'color', color, 'LineWidth', 2, 'DisplayName',...
    %     sprintf( 'D1=%.3f [%.0f%%]\nD2=%.3f [%.0f%%]', fitResult))
    
    % 3-pop fit
    popTxt = '3pop';
    [cdfFit, gof, fitResult] = fit3Expo( x( goodX), f(goodX), tau, getD);
    plot( x(1:end-2), cdfFit(x(1:end-2)), 'color', color, 'LineWidth', 2, 'DisplayName',...
        sprintf( 'D1=%.3f [%.0f%%]\nD2=%.3f [%.0f%%]\nD3=%.3f [%.0f%%]', fitResult))


    % save the fitting result
    fitRecord( c,:) = {legtxt2 legtxt cdfFit gof};
    fitRec( c,:) = { legtxt2 legtxt fitResult};
    

    %% Figure Setting
    figure( gcf), hold off
    set( gca, 'LineWidth', 1, 'FontName', 'Arial', 'FontSize', 16)
    xlabel('Squared Step (μm2)', 'FontSize', 16), ylabel('1 - CDF', 'FontSize', 16)
    set( gca, 'TickLength', [0.02, 0.01])
    legend( 'Location', 'northeast', 'box', 'off', 'FontSize', 13)
    legend( 'Location', 'southwest', 'box', 'off', 'FontSize', 13)
    title( legtxt, 'FontSize', 16)
    ylim( [0.01, 1])
    set(gca, 'YScale', 'log')

    if saveFlag
        % save the output figure
        savePath = [ 'C:\Users\yuhuanw2\Downloads\' saveDate ' RNAD stepFit Cut\'];
        if ~exist( savePath, 'dir'), mkdir( savePath), end
    
        saveName = sprintf( 'Fig_steps %s %s%s %s.svg', strain, strainName, extraName, popTxt);    
        saveas( gcf, fullfile( savePath, saveName))
    end

    fprintf( ' %s:  <D> = %.3f,  %d / %d tracks (%d+ frames)\n', matrixName, meanD, sum( cond), nTracks, minTL)  

end

% save the fitting result
savePath = 'C:\Users\yuhuanw2\Downloads\';
if ~exist( savePath, 'dir'), mkdir( savePath), end
saveName = sprintf( 'fitResult stepCDF%s %s', extraName, saveDate);
save( fullfile( savePath, saveName), 'fitRec', 'fitRecord')
fprintf( '\n   %s saved to Downloads\n', saveName)



%% Function

function [cdfFit, gof, fitResult] = fitExpo( x, f, tau, getD)

    % 1. Linear Fit
    g = fittype( 'exp( -x/b)');
    [cdfFit, gof] = fit( x, 1-f, g, 'StartPoint', tau);
    fitResult = getD( cdfFit.b);
end


function [cdfFit2, gof2, fitResult] = fit2Expo( x, f, tau, getD)

    % 2-pop fit
    g2 = fittype( 'a*exp( -x/b)+ (1-a)*exp( -x/d)');
    opts = fitoptions(g2);

        opts.StartPoint = [0.5, tau, 5*tau];
        opts.Lower = [ 0 0 0];
        opts.Upper = [1 10*tau 50*tau];

    [cdfFit2, gof2] = fit( x, 1-f, g2, opts);
        
        a = cdfFit2.a;
        b = cdfFit2.b;  d = cdfFit2.d;

        % order the two Gaussian components by their means (mu1 < mu2)
        if b > d
            [ b, d] = deal( d, b);
            a = 1 - a;
        end
        fitResult = [ getD(b), a*100, getD(d), (1-a)*100];
end

function [cdfFit3, gof3, fitResult] = fit3Expo(x, f, tau, getD)

    % 3-pop fit
    % Actual population fractions:
    %   p1 = f1
    %   p2 = (1-f1)*f2
    %   p3 = (1-f1)*(1-f2)
    
    g3 = fittype(@(f1,f2,a,b,c,x) ...
        f1*exp(-x/a) + ...
        (1-f1)*f2*exp(-x/b) + ...
        (1-f1)*(1-f2)*exp(-x/c), ...
        'independent', 'x');
    
    opts = fitoptions(g3);
    
    opts.StartPoint = [0.3, 0.43, tau, tau, tau];
    opts.Lower = [0, 0, 0, 0, 0];
    opts.Upper = [1, 1, 5*tau, 20*tau, 50*tau];
    
    [cdfFit3, gof3] = fit(x, 1-f, g3, opts);
    
    % Get fitted fractions
    f1 = cdfFit3.f1;
    f2 = (1-f1)*cdfFit3.f2;
    f3 = (1-f1)*(1-cdfFit3.f2);
    
    % Get fitted time constants
    a = cdfFit3.a;
    b = cdfFit3.b;
    c = cdfFit3.c;
    
    % Order the three populations by increasing time constant
    tauFit = [a, b, c];
    fracFit = [f1, f2, f3];
    
    [tauFit, idx] = sort(tauFit);
    fracFit = fracFit(idx);
    
    % Convert tau to D
    DFit = arrayfun(getD, tauFit);
    
    % Output:
    % [D1, f1(%), D2, f2(%), D3, f3(%)]
    fitResult = [DFit(1), fracFit(1)*100, ...
                 DFit(2), fracFit(2)*100, ...
                 DFit(3), fracFit(3)*100];
end