function rand_pt = internal_pt(cc_param,N)

R = cc_param.R;
L = cc_param.L;

rand_pt = zeros(N,3);

for ii = 1:N
    in = 0;
    while ~in 
        rand_pt(ii,1) = unifrnd(-R,R);
        rand_pt(ii,2) = unifrnd(-R,R);
        rand_pt(ii,3) = unifrnd(-L,L);
        in = (rand_pt(ii,1).^2 + rand_pt(ii,2).^2 < l(rand_pt(ii,3)).^2);
    end
 
    %{
plot3(rand_pt(:,1),rand_pt(:,2),rand_pt(:,3),'r.')
daspect([1 1 1])
%}

end

    function r = l(z)
        if z>L/2
            r = sqrt(R.^2-(z-L/2).^2);
        else
            if z<-L/2
                r = sqrt(R.^2-(z+L/2).^2);
            else
                r = R;
            end
        end
    end
end
