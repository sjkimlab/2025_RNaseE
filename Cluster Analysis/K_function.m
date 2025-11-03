function K = K_function(x,y,xK,bound,sim, cellWidth, cellLength)

%{
K_function return Ripley's K function calculated from data point (x,y)
over the domain xK 

Input: 
x
y
xK
bound
sim

Output:
K
%}

    if nargin >= 5
        if sim == 1; %then do cytoplasmic random simulation
            
            [xr,yr] = fill_rand(x,y);
            dataXY = [xr,yr];
        elseif sim == 2 %then do membrane-bound random simulation
            N = length(x);
            ratio = 2;
            cc_param=struct('R', cellWidth/2,'L', cellLength-cellWidth);
            XYZ = mix(N,ratio,cc_param);
            dataXY = [XYZ(:, 1), XYZ(:, 2)]*10^3; %convert from um to nm
        end
            
    else  
        dataXY = [x,y];
    end

    N = length(dataXY);
    A = polyarea(bound(:,1), bound(:,2));

    DIST = squareform(pdist(dataXY,'euclidean'));
    DIST = sort(DIST);

    K = zeros(length(xK),1);

    for k = 1:length(K)
        K(k) = nansum(nansum(DIST(2:end,:)<xK(k)))/N;
    end

    lambda = N/A;
    K = K./lambda;

    K = sqrt(K./pi) -(xK');

end