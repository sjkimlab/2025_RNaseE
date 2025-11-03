%{
fill_rand takes in 2D coordinates (x,y) and returns a randomly generated
data based on the input data. fill_rand will generated a boarder based on
the input data and fill with the same number of data points as input. 
%}
function [rand_x,rand_y] = fill_rand(x,y)

pt = length(x);
bound = boundary(x,y);
outline_x = x(bound);
outline_y = y(bound);

pgon = polyshape(outline_x,outline_y);
[cx, cy] = centroid(pgon);
factor = 1.1;
m = scale(pgon, factor, [cx cy]);

outline_x = smooth(m.Vertices(:,1));
outline_y = smooth(m.Vertices(:,2));

min_x = min(outline_x);
max_x = max(outline_x);
min_y = min(outline_y);
max_y = max(outline_y);

rand_x = zeros(pt,1);
rand_y = zeros(pt,1);
for ii = 1:pt;
    in = 0;
    while ~in;
    rand_x(ii) = unifrnd(min_x,max_x);
    rand_y(ii) = unifrnd(min_y,max_y);
    in=inpolygon(rand_x(ii),rand_y(ii),outline_x,outline_y);
    end
end

end
