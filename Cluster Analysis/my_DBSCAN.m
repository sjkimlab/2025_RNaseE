%{
my_DBSCAN takes input 2D coordinate x_coord, y_coord and DBSCAN parameters
eps and minpt. (use nm)
eps is the radius of circle which neighboring points will be searched for.
(ex, 40 nm)
minpt is the minimum point required within circle of radius eps for a point
to qualify as a core point. (ex, 4 points)
written by Maggie for Sangjin Kim Lab UIUC

The return values: 
'scan' contains group number with associated data point indexed by column
index. 
'avg_size' is the average data points per cluster 
'cluster_num' is the total number of clusters
%}
function [scan,avg_size,cluster_num] = my_DBSCAN(x_coord,y_coord,eps,minpt)

subplot(2,1,1);
scan = dbscan([x_coord,y_coord],eps,minpt);
h = gscatter(x_coord *10^-3, y_coord*10^-3 ,scan,'','.',5);
no_group = h(1);
no_group.Color = 'k';
xlabel('\mum', 'FontSize', 14)
ylabel('\mum', 'FontSize', 14)
legend('off')    

subplot(2,1,2);

hist_scan = (scan(scan~=-1))';
u = unique(hist_scan);
hist_scan_unique = histc(hist_scan,u);

cluster_size = unique(hist_scan_unique,'stable');
tot_molecule = zeros(1,length(cluster_size));

for ii = 1:length(cluster_size);
    for jj = 1:length(hist_scan_unique);
        if hist_scan_unique(jj) == cluster_size(ii);
            tot_molecule(ii) = tot_molecule(ii) + cluster_size(ii);
        end
    end
end

bar(cluster_size,tot_molecule)
xlabel('cluster size', 'FontSize', 14)
ylabel('molecues in cluster', 'FontSize', 14)


cluster_num = length(u);
num_in_cluster = nansum(tot_molecule);
avg_size = num_in_cluster/cluster_num;
fprintf('total cluster = %d \n number of molecules in cluster = %d \n average cluster size = %0.1f nm \n \n ',...
    cluster_num,num_in_cluster,avg_size)

end
