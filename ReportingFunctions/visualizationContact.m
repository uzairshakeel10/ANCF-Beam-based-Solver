function visualizationContact(Gap,Body1,Body2,Show)
    

if Show  
    
    figure();
    axis equal 
    visualization(Body1,Body1.q,'none',Show);    
    visualization(Body2,Body2.q,'none',Show);

    P = Gap.Points;
    if isempty(P)
        disp('No contact points to show')
        return
    end

    x = P(:,1);
    y = P(:,2);
    z = P(:,3);
    c = abs(P(:,4));

    if rank([z y] - mean([z y],1)) == 2 % a surface needs points that are not on one line
        tri = delaunay(z,y);  
        trisurf(tri, x, y, z, c, 'FaceColor','interp', 'EdgeColor','none');
    end

    colormap jet
    colorbar
    title(['Total gap: ' ,num2str(Gap.Total) ,'  , Maximum gap ', num2str(Gap.Maximum)],'FontName','Times New Roman','FontSize',20);  

    plot3(x,y,z,'or') % checking contact points


else
    disp('No contact visualization')
end     