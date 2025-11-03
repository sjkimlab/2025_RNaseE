%{
get_bound takes in 2D coordinates (x,y) and returns a fitted boundary based
on a algorithm
%}
function bound = get_bound(x,y)

bound = boundary(x,y);
outline_x = x(bound);
outline_y = y(bound);

pgon = polyshape(outline_x,outline_y);
[cx, cy] = centroid(pgon);
factor = 1.1;
m = scale(pgon, factor, [cx cy]);

outline_x = smooth(m.Vertices(:,1));
outline_y = smooth(m.Vertices(:,2));

outline_x = [outline_x;outline_x(1)];
outline_y = [outline_y;outline_y(1)];

bound = [outline_x,outline_y];


end


