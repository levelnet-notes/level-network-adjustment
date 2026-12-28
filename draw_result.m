% Plot the current calculation in the same standard MATLAB figure.
vizTopics = {'Matrix construction','Linear system','Gram matrix', ...
    'Cofactor propagation','Condition equations','Corrections', ...
    'Route precision','Design matrix','Height precision','Differences'};
vizFig = figure(1);
clf(vizFig);
set(vizFig,'WindowStyle','normal','MenuBar','figure','ToolBar','figure', ...
    'NumberTitle','on','Name',['MATLAB R' version('-release') ' - ' vizTopics{pageNumber}], ...
    'Units','pixels','Position',[980 90 500 650],'Color','w','Visible','on');
vizRoutes = {'AC','AD','BC','BD','CD','CE','EB'};
vizSquare = [55 104 390 390];
switch pageNumber
    case 1
        vizMatrix(vizFig,[33 365 194 194],D,'%d','D','Zero matrix');
        vizMatrix(vizFig,[273 365 194 194],E,'%d','E','Identity matrix');
        vizMatrix(vizFig,[124 30 252 252],P,'%d','P','Diagonal matrix');
    case 2
        vizAx = axes('Parent',vizFig,'Units','pixels','Position',[76 120 385 405]);
        vizBars = bar(vizAx,[X Xi],0.86,'EdgeColor','none');
        vizBars(1).FaceColor = [0.03 0.42 0.45];
        vizBars(2).FaceColor = [0.85 0.43 0.16];
        set(vizAx,'FontSize',13,'Box','off','YGrid','on','XTick',1:numel(X), ...
            'XTickLabel',{'X1','X2','X3','X4'});
        title(vizAx,'Two solutions of NX = W','FontSize',17);
        subtitle(vizAx,sprintf('Maximum difference: %.2e',norm(X-Xi,inf)),'FontSize',12);
        legend(vizAx,{'Left division','Inverse'},'Orientation','horizontal', ...
            'Location','southoutside','Box','off','FontSize',12);
    case 3
        vizMatrix(vizFig,vizSquare,B,'%d','Gram matrix B', ...
            sprintf('Before changing A(3,3) to %d',A(3,3)));
    case 4
        vizMatrix(vizFig,vizSquare,Qphi,'%d','Function cofactors', ...
            sprintf('Std. error of F = %.6f     p_2 = %.2f',sigmaF,p2));
    case 5
        vizMatrix(vizFig,vizSquare,Naa,'%.1f','Normal matrix N_{aa}', ...
            sprintf('%d independent conditions',rank(A)));
    case 6
        vizLevels(vizFig,V,vizRoutes,'Observation corrections', ...
            sprintf('Unit weight std. error = %.4f mm',s0),'Correction (mm)');
    case 7
        vizLevels(vizFig,[sigmaCD; s0*sqrt(QE)],{'CD','ACE','BE'}, ...
            'Precision by route',sprintf('E via ACE and BE: %.6f m',mean(HE)), ...
            'Standard error (mm)');
    case 8
        vizAx = vizMatrix(vizFig,[115 75 290 460],B,'%d','Design matrix B', ...
            sprintf('%d observations, %d unknowns',size(B,1),size(B,2)));
        set(vizAx,'XTickLabel',{'C','D','E'},'YTickLabel',vizRoutes);
    case 9
        vizLevels(vizFig,S*sqrt(diag(Q11)),{'C','D','E'},'Adjusted heights', ...
            sprintf('Unit weight std. error = %.4f mm',S),'Standard error (mm)');
    case 10
        vizLevels(vizFig,S*sqrt([Q22(5,5);QDE]),{'CD','DE'},'Height differences', ...
            'CD observed directly, DE derived','Standard error (mm)');
end
drawnow;

function ax = vizMatrix(fig,box,M,fmt,heading,note)
ax = axes('Parent',fig,'Units','pixels','Position',box);
[nr,nc] = size(M);
scale = max(1,max(abs(M(:))));
imagesc(ax,M,[-scale scale]);
colormap(ax,interp1([-1 0 1],[0.69 0.24 0.09;0.93 0.95 0.97;0.02 0.35 0.40], ...
    linspace(-1,1,257)));
set(ax,'FontSize',11,'XTick',1:nc,'YTick',1:nr,'TickLength',[0 0],'Box','off');
if box(3)<260
    set(ax,'XTick',[],'YTick',[]);
end
for r = 1:nr-1
    line(ax,[0.5 nc+0.5],[r r]+0.5,'Color','w');
end
for c = 1:nc-1
    line(ax,[c c]+0.5,[0.5 nr+0.5],'Color','w');
end
for i = 1:nr
    for j = 1:nc
        ink = [0.07 0.15 0.23];
        if abs(M(i,j)) > 0.58*scale
            ink = [1 1 1];
        end
        text(ax,j,i,sprintf(fmt,M(i,j)),'HorizontalAlignment','center', ...
            'FontSize',min(19,round(box(3)/nc/3.5)),'FontWeight','bold','Color',ink);
    end
end
title(ax,heading,'FontSize',17);
subtitle(ax,note,'FontSize',12);
end

function vizLevels(fig,val,labels,heading,note,xname)
ax = axes('Parent',fig,'Units','pixels','Position',[75 90 390 425]);
bars = barh(ax,val,0.48,'FaceColor','flat','EdgeColor','none');
colors = repmat([0.04 0.41 0.46],numel(val),1);
colors(val<0,:) = repmat([0.77 0.34 0.15],nnz(val<0),1);
bars.CData = colors;
set(ax,'YDir','reverse','YTick',1:numel(val),'YTickLabel',labels, ...
    'FontSize',13,'Box','off','XGrid','on','TickLength',[0 0]);
lo = min([0;val(:)]);
hi = max([0;val(:)]);
span = hi-lo;
xlim(ax,[lo-0.3*span*(lo<0) hi+0.3*span]);
for k = 1:numel(val)
    side = 'left';
    step = 0.02*span;
    if val(k)<0
        side = 'right';
        step = -step;
    end
    text(ax,val(k)+step,k,sprintf('%.4f',val(k)), ...
        'HorizontalAlignment',side,'FontSize',12,'Color',[0.07 0.15 0.23]);
end
xlabel(ax,xname,'FontSize',13);
title(ax,heading,'FontSize',17);
subtitle(ax,note,'FontSize',12);
end
