% this is a file to set up and run Maggie's DBscan code to look for
% clusters in a cell, will run first DBSCAN (to know about clusters) and
% then run K_function
%Written by Laura Troyer for Sangjin Kim Lab

%load data
eps = 40; %nm, radius of search circle
minpt = 4; %min number of points in the search radius


simUse = 2; %1 for cytoplasmic comparison, 2 for membrane-bound comparison

for n = [63] %n is for the strain location in cell structure totalTracksAll where totalTracksAll{n} is a vector with the number of tracks per individual cell

    n
    find1 = find(totalTracksAll{n} >= 300);
    find2 = find(totalTracksAll{n} < inf);
    cells = intersect(find1, find2);
    
    %now ensure that these cells are "filled" from spotNorm shift back
    cellFilled = [cellInfoAll{n}.cellFilled];
    cellFilled = cellFilled(cells);
    cells = cells.*cellFilled;
    cells(find(cells == 0)) = [];
    cellsList{n} = cells;
    
    clear areaVector
     i = 1;
    %all cells data of strain type n is in TrackAveAll{n}
    for cells = cellsList{n}
        use = find(TrackAveAll{n}(:, 4) == cells);
        x_coord = TrackAveAll{n}(use, 15);
        y_coord = TrackAveAll{n}(use, 16);
        
        fprintf('modified cell number %0f \n', cells)
        figure
        [scan,avg_size,cluster_num] = my_DBSCAN(x_coord,y_coord,eps,minpt); %input x and y coordinates in units of nm
        sgtitle([strainNameList{n} ', cell ' num2str(cells)])
%     %do something with this data...    
        
    
    
    %now get statistical significance of these clusters using K_function.m

    %get the collected data
    xK = linspace(0,200);
    bound = get_bound(x_coord, y_coord); %x,y is position of spot

    %find K using experiment data
    resultData = K_function(x_coord, y_coord, xK, bound); %leave last input empty

    %to find K using simulated data call
    cellWidth = cellInfoAll{n}(cells).cellWidth * 10^6; %convert to um
    cellLength = cellInfoAll{n}(cells).cellLength * 10^6; %convert to um
    resultSimulated = K_function(x_coord, y_coord, xK, bound, simUse, cellWidth, cellLength); %Note, simUse controls if the x,y data is compared to membrane-bound simulation or cytoplasmic simulation
    
    %plot
    figure
    hold on
    plot(xK, resultData, 'b', 'DisplayName', 'data')
    plot(xK, resultSimulated, 'r', 'DisplayName', 'simulated')
    legend('Location', 'northwest')
    xlabel('radius (nm)', 'FontSize', 16)
    ylabel('clustering metric (nm)', 'FontSize', 16)
    title([ strainNameList{n} ', cell ' num2str(cells) ]);
    ylim([-50, 150])
    grid on
%     
    %get the difference in area between the curves for the histogram
    %analysis
    area = trapz(xK, resultData-resultSimulated);
    areaVector(i) = area;
    i = i + 1;
    
   
    end
    
    figure(800)
    hold on
    histogram(areaVector, 'BinWidth', 1000, 'DisplayName', [strainNameList{n}  10 num2str(length(cellsList{n})) ' cells' 10 'mean = ' num2str(mean(areaVector)) ])
    xlabel('area between data/theory curves', 'FontSize', 16)
    ylabel('counts', 'FontSize', 16)
    legend show
     title('"filled" cells')
    
end