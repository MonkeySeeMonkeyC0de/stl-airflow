function result = stlAirflow(file,speeds,direction,N,showViewer)
% STLAIRFLOW  3-D potential flow in the frame of a translating object.
% MATLAB R2020b or later. Run stlAirflow to pick an STL.
% Drag the 3D scene to orbit. Move the depth slider to peel layers.
% The original triangles are rendered at every grid setting. Compare
% geometry shows the actual cell faces used by the solver alongside.
% The grid is uniform near the body and stretched in the far field.
% Choose N=32 for a first look, then compare 48 and 64 if memory permits.
% Pass false as the fifth input for a numerical run without a figure.
% Cleanup affects only the simulation. The STL on disk stays unchanged.
% For imperfect meshes inspect Compare geometry before using the results.
% r.mesh reports edge counts after cleanup and any approximation.
% r = stlAirflow('demo',[5 15 30],[1 0 0],24);
% r = stlAirflow('body.stl',[10 20],[0 1 0],32);
% direction is the object's travel vector in STL axes. N is the number
% of cells across the longest dimension. Memory grows roughly as N^3.
% Relative velocity at speed S is S times each of r.u, r.v, r.w.
% Add S*r.direction componentwise for velocity in the still-air frame.
% Inviscid slip walls. No drag, separation, wake or compressibility model.
result = [];
if nargin<5, showViewer=true; end
if nargin < 1
    [name,path] = uigetfile('*.stl','Choose an STL model');
    if isequal(name,0), return, end
    file = fullfile(path,name);
    a = inputdlg({'Object speeds in m/s (space separated)', ...
        'Travel direction [X Y Z] (space separated)','Cells across longest dimension (12-80)'}, ...
        'Airflow through still air',[1 52],{'5 15 30','1 0 0','32'});
    if isempty(a), return, end
    speeds = numbers(a{1}); direction = numbers(a{2}); N = str2double(a{3});
else
    if nargin < 2, speeds = [5 15 30]; end
    if nargin < 3, direction = [1 0 0]; end
    if nargin < 4, N = 32; end
end
validateattributes(speeds,{'numeric'},{'vector','real','finite','nonempty','nonnegative'});
validateattributes(direction,{'numeric'},{'vector','real','finite','numel',3});
validateattributes(N,{'numeric'},{'scalar','integer','>=',12,'<=',80});
direction = double(direction(:)');
assert(norm(direction)>0,'Travel direction must be nonzero.');
direction = direction/norm(direction);
speeds = double(speeds(:)');
if max(speeds)>100, warning('Compressibility may be important at these speeds.'); end
if strcmpi(file,'demo')
    [X,Y,Z] = sphere(32);
    V = unique(round(1e12*[X(:) Y(:) Z(:)])/1e12,'rows');
    F = convhull(V);
else
    T = stlread(file);
    V = double(T.Points);
    F = double(T.ConnectivityList);
end
% Keep a separate, unmodified copy for the 3D patch. No decimation.
rawV = V; rawF = F;
[V,F,meshInfo] = cleanMesh(V,F);
meshInfo.triangles = size(rawF,1);
meshInfo.cellsAcross = N;
lo = min(V,[],1); extent = max(V,[],1)-lo;
assert(all(extent>0),'The STL is flat. Add thickness and export a solid from CAD.');
h = max(extent)/N;
center = lo+extent/2;
gridV = (V-center)/h;
[g,widths] = makeGrid(extent/h,N);
fprintf('Rasterizing %d triangles...\n',size(F,1));
[solid,meshInfo] = classifyCells(gridV,F,g,meshInfo);
if ~any(solid(:))
    error('stlAirflow:NoVolume', ['No solid volume resolved. Try a finer grid up to 80 cells. ' ...
        'For a sheet or open shell, add thickness or export a closed solid from CAD.']);
end
fprintf('Solving on %d cells...\n',numel(solid));
[U,residual] = solveFlow(solid,-direction,g,widths);
speed = sqrt(U{1}.^2+U{2}.^2+U{3}.^2);
for d=1:3, g{d} = center(d)+h*g{d}; end
result = struct('x',g{1},'y',g{2},'z',g{3},'solid',solid,'u',U{1}, ...
    'v',U{2},'w',U{3},'speedRatio',speed,'direction',direction, ...
    'speeds',speeds,'relativeResidual',residual,'mesh',meshInfo,'cellSize',h);
if showViewer
    viewer(g,U,speed,solid,speeds,direction,rawV,rawF,meshInfo,h);
end
end

function v = numbers(s)
v = str2double(regexp(strtrim(s),'[ ,;]+','split'));
end

function [V,F,info] = cleanMesh(V,F)
assert(~isempty(F) && all(isfinite(V(:))),'STL must contain finite triangles.');
% Merge exact matches, including vertices stored once per triangle.
[V,~,map] = unique(V,'rows');
F = reshape(map(F),[],3);
u = V(F(:,2),:)-V(F(:,1),:);
v = V(F(:,3),:)-V(F(:,1),:);
flat = all(cross(u,v,2)==0,2);
info.collapsed = nnz(flat);
F(flat,:) = [];
assert(~isempty(F),'The STL contains only collapsed triangles.');
% Compare vertex sets irrespective of triangle winding.
[~,keep] = unique(sort(F,2),'rows');
info.duplicates = size(F,1)-numel(keep);
F = F(keep,:);
[used,~,map] = unique(F(:));
V = V(used,:);
F = reshape(map,[],3);
edges = sort([F(:,[1 2]); F(:,[2 3]); F(:,[3 1])],2);
[~,~,e] = unique(edges,'rows');
counts = accumarray(e,1);
info.openEdges = nnz(counts==1);
info.sharedByMoreThanTwo = nnz(counts>2);
fprintf('Removed %d duplicate and %d collapsed triangles.\n',info.duplicates,info.collapsed);
fprintf('Remaining edges with one face: %d, with more than two: %d.\n', ...
    info.openEdges,info.sharedByMoreThanTwo);
end

function [solid,info] = classifyCells(V,F,g,info)
[solid,bad] = raster(V,F,g);
info.unpairedRays = nnz(bad);
info.approximate = info.openEdges>0 || info.sharedByMoreThanTwo>0 || any(bad(:));
info.disputedCells = 0;
if ~info.approximate, return, end
% A ray with odd parity abstains. Use the majority of paired rays.
% A tie or no evidence leaves the cell outside the estimated solid.
votes = uint8(solid);
abstain = repmat(uint8(bad),1,1,size(solid,3));
for order = [2 3 1; 3 1 2]'
    axesOrder = order';
    [inside,bad] = raster(V(:,axesOrder),F,g(axesOrder));
    info.unpairedRays = info.unpairedRays + nnz(bad);
    votes = votes + uint8(ipermute(inside,axesOrder));
    skipped = repmat(uint8(bad),1,1,size(inside,3));
    abstain = abstain + ipermute(skipped,axesOrder);
end
solid = votes>=2 | (votes==1 & abstain==2);
info.disputedCells = nnz(votes>0 & votes+abstain<3);
warning('stlAirflow:Approximation', ...
    ['Estimated the solid from three directions. Ignored %d unpaired rays. ' ...
     'Gaps may close and thin features may disappear. Use Compare geometry.'], ...
    info.unpairedRays);
end

function [solid,bad] = raster(V,F,g)
% Cast parallel +Z rays. Each triangle crossing toggles inside/outside.
x=g{1}; y=g{2}; z=g{3};
hits = false(numel(x),numel(y),numel(z));
for k=1:size(F,1)
    P=V(F(k,:),:);
    i=find(x>=min(P(:,1)) & x<=max(P(:,1)));
    j=find(y>=min(P(:,2)) & y<=max(P(:,2)));
    if isempty(i) || isempty(j), continue, end
    a=P(1,:); b=P(2,:)-a; c=P(3,:)-a;
    det2=b(1)*c(2)-b(2)*c(1);
    if abs(det2)<1e-14, continue, end
    [I,J]=ndgrid(i,j);
    X=reshape(x(I),size(I))-a(1); Y=reshape(y(J),size(J))-a(2);
    s=(X*c(2)-Y*c(1))/det2; t=(Y*b(1)-X*b(2))/det2;
    keep=s>=0 & t>=0 & s+t<=1;
    % Triangle crossings lie entirely in the uniform core.
    mid=(numel(z)+1)/2;
    K=floor(a(3)+b(3)*s(keep)+c(3)*t(keep)-z(mid))+mid+1;
    id=sub2ind(size(hits),I(keep),J(keep),K);
    hits(id)=~hits(id);
end
solid=mod(cumsum(hits,3),2)>0;
bad=solid(:,:,end);
solid=solid & ~bad;
end

function [g,widths] = makeGrid(span,N)
% Grid distances in units of the near-body cell width. The far boundary
% stays at least one body length from each side of the bounding box.
g = cell(1,3); widths = cell(1,3);
outer = 1.20.^(1:40);
outer = outer(1:find(cumsum(outer)>=N,1));
for d=1:3
    m = ceil(span(d)/2)+ceil(.13*N);
    positive = [1:m, m+.5+cumsum(outer)-outer/2];
    % A small asymmetric shift avoids rays exactly on common mesh edges.
    g{d} = [-fliplr(positive) 0 positive]+1e-5*sqrt(1+d);
    widths{d} = [fliplr(outer) ones(1,2*m+1) outer];
end
end

function [U,residual] = solveFlow(solid,wind,g,widths)
% Finite volumes for the disturbance potential. Set zero disturbance on
% the outer shell and zero total normal flow across solid faces.
sz=size(solid); n=numel(solid);
free=~solid;
free([1 end],:,:)=false; free(:,[1 end],:)=false; free(:,:,[1 end])=false;
stride=[1 sz(1) sz(1)*sz(2)];
w=cell(1,3); spacing=cell(1,3);
for d=1:3
    shape=[1 1 1]; shape(d)=sz(d);
    w{d}=reshape(widths{d},shape);
    spacing{d}=reshape([diff(g{d}) 1],shape);
end
rhs=zeros(sz); diagonal=zeros(sz);
upper=spalloc(n,n,3*n);
for d=1:3
    other=setdiff(1:3,d);
    area=w{other(1)}.*w{other(2)};
    open=~solid & ~circshift(solid,-1,d);
    last={':',':',':'}; last{d}=sz(d);
    open(last{:})=false;
    face=area.*open;
    rhs=rhs+wind(d)*(face-circshift(face,1,d));
    weight=face./spacing{d};
    diagonal=diagonal+weight+circshift(weight,1,d);
    % Each positive-axis link appears once. spdiags aligns by column.
    upper=upper+spdiags(circshift(-weight(:),stride(d)),stride(d),n,n);
end
clear weight face open
free=free(:);
upper=upper(free,free);
nf=nnz(free);
% Tiny shift fixes the potential gauge in isolated cavities.
A=spdiags(diagonal(free)+1e-11,0,nf,nf)+upper+upper';
clear upper diagonal
L=ichol(A,struct('diagcomp',0.001));
[q,flag,residual]=pcg(A,rhs(free),1e-7,900,L,L');
assert(flag==0,'Solver did not converge. Try a lower resolution.');
clear A L rhs
p=zeros(sz); p(free)=q;
U=cell(1,3);
for d=1:3
    flux=wind(d)+(circshift(p,-1,d)-p)./spacing{d};
    flux(solid | circshift(solid,-1,d))=0;
    u=(flux+circshift(flux,1,d))/2;
    u(solid)=NaN; U{d}=u;
end
end

function viewer(g,U,speed,solid,speeds,direction,V,F,info,h)
% The mesh is persistent. Only the flow surfaces change during peeling.
paper=[.96 .975 .99]; ink=[.09 .17 .26]; accent=[.02 .36 .43];
fig=figure('Name','STL airflow  |  Object frame','NumberTitle','off', ...
    'Color','w','Units','normalized','Position',[.05 .07 .90 .84]);
panel=uipanel('Parent',fig,'Units','normalized','Position',[0 0 .235 1], ...
    'BackgroundColor',paper,'BorderType','none');
ax=axes('Parent',fig,'Units','normalized','Position',[.30 .14 .56 .73]);
hold(ax,'on');
set(ax,'Color','w','XColor',ink,'YColor',ink,'ZColor',ink,'Box','on', ...
    'GridAlpha',.12,'SortMethod','depth');
grid(ax,'on'); colormap(ax,turbo(256));
cb=colorbar(ax,'eastoutside');
set(ax,'Position',[.30 .14 .56 .73]);
set(cb,'Units','normalized','Position',[.90 .21 .015 .59]);
if isprop(cb,'Label')
    set(get(cb,'Label'),'String','Relative airspeed (m/s)');
else
    ylabel(cb,'Relative airspeed (m/s)');
end
model=patch('Parent',ax,'Vertices',V,'Faces',F,'EdgeColor','none', ...
    'FaceColor',[.74 .79 .85],'FaceLighting','flat','AmbientStrength',.45, ...
    'DiffuseStrength',.65,'SpecularStrength',.18,'BackFaceLighting','reverselit');
light('Parent',ax,'Position',[1 -2 3],'Style','infinite');
light('Parent',ax,'Position',[-2 1 -1],'Color',[.45 .5 .55]);
layers=hggroup('Parent',ax);
arrows=hggroup('Parent',ax);
names='XYZ'; orders=[1 2 3;1 3 2;2 3 1];
mid=(size(solid)+1)/2;
count=info.cellsAcross;
peak=max(speed(isfinite(speed)));
near=cell(1,3); fullGrid=cell(1,3);
for d=1:3
    fullGrid{d}=1:numel(g{d});
    half=ceil((max(V(:,d))-min(V(:,d)))/(2*h)) + ceil(.18*count);
    half=min(half,mid(d)-1);
    near{d}=mid(d)+(-half:half);
end
label('AIRFLOW   /   3D',.937,.046,13);
label('Object speed',.89,.035,10);
choices=arrayfun(@(s)sprintf('%g m/s',s),speeds,'UniformOutput',false);
picker=control('popupmenu',choices,[.07 .84 .86 .047],@refresh);
set(picker,'Value',numel(speeds));
label('View',.795,.034,10);
mode=control('popupmenu',{'3D layers','3D single plane','2D section','STL only'}, ...
    [.07 .746 .86 .047],@changeMode);
label('Layer orientation',.699,.034,10);
plane=control('popupmenu',{'XY   /   peel along Z','XZ   /   peel along Y','YZ   /   peel along X'}, ...
    [.07 .65 .86 .047],@changePlane);
readout=label('Depth',.597,.04,10);
depth=control('slider','',[.07 .554 .86 .038],@refresh);
back=control('pushbutton','- 1',[.07 .497 .23 .047],@(~,~) step(-1));
centerButton=control('pushbutton','Center',[.32 .497 .36 .047],@(~,~) centerSlice());
forward=control('pushbutton','+ 1',[.70 .497 .23 .047],@(~,~) step(1));
reverse=control('checkbox','Peel from opposite side',[.07 .447 .91 .044],@refresh);
label('Airflow opacity',.396,.038,10);
opacity=control('slider','',[.07 .359 .86 .036],@refresh);
set(opacity,'Value',.80,'SliderStep',[.05 .2]);
vectors=control('checkbox','Flow arrows',[.07 .299 .90 .045],@refresh);
set(vectors,'Value',1);
body=control('checkbox','Show original STL',[.07 .251 .90 .045],@refresh);
set(body,'Value',1);
domain=control('checkbox','Full flow domain',[.07 .203 .90 .045],@changeExtent);
control('pushbutton','Reset view',[.07 .133 .86 .053],@(~,~) resetView());
control('pushbutton','Compare geometry',[.07 .063 .86 .053], ...
    @(~,~) compareGeometry(V,F,g,solid,h));
label(sprintf('%d input triangles',size(F,1)),.009,.037,9);
status=sprintf('Grid   %d cells across object     |     Cell width   %.5g STL units',count,h);
if info.approximate
    status=[status '     |     Estimated solid. Check geometry.'];
    statusColor=[.76 .28 .04];
else
    statusColor=ink;
end
uicontrol('Parent',fig,'Style','text','Units','normalized','Position',[.245 .015 .75 .045], ...
    'String',status,'BackgroundColor','w','ForegroundColor',statusColor,'FontSize',10);
was2D=false;
configureDepth(.68);
changeMode([],[]);

    function item=control(kind,caption,pos,action)
        item=uicontrol('Parent',panel,'Units','normalized','Style',kind, ...
            'Position',pos,'String',caption,'Callback',action, ...
            'ForegroundColor',ink,'BackgroundColor','w','FontSize',10);
        if strcmp(kind,'checkbox'), set(item,'BackgroundColor',paper); end
    end
    function item=label(caption,y,height,pt)
        item=control('text',caption,[.07 y .91 height],[]);
        set(item,'FontSize',pt,'HorizontalAlignment','left','FontWeight','bold', ...
            'BackgroundColor',paper,'ForegroundColor',accent);
    end
    function region=regionIndices()
        if get(domain,'Value'), region=fullGrid; else, region=near; end
    end
    function configureDepth(fraction)
        ids=regionIndices(); normal=orders(get(plane,'Value'),3);
        low=ids{normal}(1); high=ids{normal}(end);
        set(depth,'Min',low,'Max',high,'Value',round(low+fraction*(high-low)), ...
            'SliderStep',[1 min(5,high-low)]/(high-low));
    end
    function step(amount)
        k=round(get(depth,'Value'))+amount;
        set(depth,'Value',max(get(depth,'Min'),min(k,get(depth,'Max'))));
        refresh([],[]);
    end
    function centerSlice()
        configureDepth(.5); refresh([],[]);
    end
    function changePlane(~,~)
        configureDepth(.5);
        if get(mode,'Value')==3, resetView(); else, refresh([],[]); end
    end
    function changeExtent(~,~)
        k=get(depth,'Value');
        configureDepth(.5);
        set(depth,'Value',max(get(depth,'Min'),min(k,get(depth,'Max'))));
        resetView();
    end
    function changeMode(~,~)
        style=get(mode,'Value');
        set([plane depth back forward centerButton opacity vectors],'Enable',onOff(style~=4));
        set(reverse,'Enable',onOff(style==1));
        set(body,'Enable',onOff(style==1 || style==2));
        is2D=style==3;
        if is2D~=was2D || isempty(get(ax,'UserData'))
            was2D=is2D; set(ax,'UserData',1);
            resetView();
        else
            refresh([],[]);
        end
    end
    function resetView()
        ids=regionIndices(); order=orders(get(plane,'Value'),:);
        bounds=zeros(3,2);
        for dim=1:3, bounds(dim,:)=g{dim}(ids{dim}([1 end])); end
        rotate3d(fig,'off');
        axis(ax,'normal');
        set(ax,'CameraViewAngleMode','auto','CameraPositionMode','auto', ...
            'CameraTargetMode','auto','CameraUpVectorMode','auto');
        if get(mode,'Value')==3
            axis(ax,[bounds(order(1),:) bounds(order(2),:) -h h]);
            view(ax,2); daspect(ax,[1 1 1]);
            xlabel(ax,[names(order(1)) ' (STL units)']); ylabel(ax,[names(order(2)) ' (STL units)']);
            zlabel(ax,''); set(ax,'Color',[.17 .22 .29]);
        else
            axis(ax,[bounds(1,:) bounds(2,:) bounds(3,:)]);
            view(ax,[-38 26]); daspect(ax,[1 1 1]); axis(ax,'vis3d');
            xlabel(ax,'X'); ylabel(ax,'Y'); zlabel(ax,'Z'); set(ax,'Color','w');
            rotate3d(fig,'on');
        end
        refresh([],[]);
    end
    function refresh(~,~)
        style=get(mode,'Value'); flat=style==3;
        order=orders(get(plane,'Value'),:); normal=order(3);
        k=round(get(depth,'Value')); set(depth,'Value',k);
        set(readout,'String',sprintf('Depth   %c = %.5g',names(normal),g{normal}(k)));
        S=speeds(get(picker,'Value'));
        set(model,'Visible',onOff(style==4 || (~flat && get(body,'Value'))));
        set(cb,'Visible',onOff(style~=4));
        delete(allchild(layers)); delete(allchild(arrows));
        caxis(ax,[0 max(eps,max(speeds)*peak)]);
        if style==4
            title(ax,{'Original STL   |   Full triangle mesh','Drag to rotate'});
            return
        end
        ids=regionIndices(); indices=k;
        if style==1
            indices=peelIndices(ids{normal},k,get(reverse,'Value'));
        end
        alpha=get(opacity,'Value');
        for sliceIndex=indices
            [xyz,C,sel]=sliceData(g,speed,ids,order,sliceIndex);
            active=sliceIndex==k;
            if flat
                xyz={xyz{order(1)},xyz{order(2)},zeros(size(C))};
                layerAlpha=alpha;
            elseif active
                layerAlpha=alpha;
            else
                layerAlpha=.14*alpha;
            end
            % A missing vertex removes the face, leaving the solid exposed.
            xyz{3}(~isfinite(C))=NaN;
            surface('Parent',layers,'XData',xyz{1},'YData',xyz{2},'ZData',xyz{3}, ...
                'CData',S*C,'FaceColor','interp','EdgeColor','none', ...
                'FaceLighting','none','FaceAlpha',layerAlpha,'HitTest','off');
            if active && get(vectors,'Value') && S>0
                drawVectors(arrows,xyz,U,sel,order,flat,h,count);
            end
        end
        if flat
            hint='2D section   |   Arrows show in-plane velocity';
        else
            hint=sprintf('Drag to rotate    |    %d visible plane(s)    |    Travel [%.2g %.2g %.2g]', ...
                numel(indices),direction);
        end
        title(ax,{sprintf('Object speed   %g m/s      %c = %.5g',S,names(normal),g{normal}(k)),hint});
    end
end

function state=onOff(enabled)
if enabled, state='on'; else, state='off'; end
end

function indices=peelIndices(range,k,reverse)
% Keep the background sheets fixed in space as the cut moves one cell.
stack=unique(round(linspace(range(1),range(end),13)));
if reverse, indices=[fliplr(stack(stack>k)) k];
else, indices=[stack(stack<k) k]; end
end

function [xyz,C,sel]=sliceData(g,speed,ids,order,k)
% All three supported orders keep the non-singleton indices ascending.
a=order(1); b=order(2); c=order(3);
sel=ids; sel{c}=k;
[xyz{a},xyz{b}]=ndgrid(g{a}(sel{a}),g{b}(sel{b}));
xyz{c}=repmat(g{c}(k),size(xyz{a}));
C=reshape(speed(sel{:}),size(xyz{a}));
end

function drawVectors(parent,xyz,U,sel,order,flat,h,N)
% Explicit line segments and arrowheads stay in the same graphics group.
stride=max(2,round(N/12));
ii=1:stride:size(xyz{1},1); jj=1:stride:size(xyz{1},2);
P=zeros(numel(ii)*numel(jj),3); D=P;
for d=1:3
    t=xyz{d}(ii,jj); P(:,d)=t(:);
    vel=reshape(U{d}(sel{:}),size(xyz{1}));
    t=vel(ii,jj); D(:,d)=t(:);
end
if flat
    D=D(:,order); D(:,3)=0;
    P(:,3)=.01*h;
end
valid=all(isfinite([P D]),2) & sum(D.^2,2)>1e-10;
P=P(valid,:); D=D(valid,:)*(.58*h*stride);
if isempty(D), return, end
basis=repmat([0 0 1],size(D,1),1);
vertical=abs(D(:,3))>.9*sqrt(sum(D.^2,2));
basis(vertical,:)=repmat([0 1 0],nnz(vertical),1);
side=cross(D,basis,2);
side=side./sqrt(sum(side.^2,2)).*(.12*sqrt(sum(D.^2,2)));
tip=P+D; root=P+.70*D;
coords=cell(1,3);
for d=1:3
    points=[P(:,d) tip(:,d) root(:,d)+side(:,d) tip(:,d) root(:,d)-side(:,d) nan(size(D,1),1)];
    coords{d}=reshape(points',[],1);
end
line('Parent',parent,'XData',coords{1},'YData',coords{2},'ZData',coords{3}, ...
    'Color',[.08 .12 .18],'LineWidth',1,'HitTest','off');
end

function [vertices,faces]=cellBoundary(g,solid,h)
% Only cells in the uniform part of the grid can contain the STL.
% Draw their true exposed square faces, with no surface smoothing.
parts=cell(1,6); block=0;
for d=1:3
    sideAxes=mod([d d+1],3)+1;
    for s=[-1 1]
        exposed=solid & ~circshift(solid,-s,d);
        [i,j,k]=ind2sub(size(solid),find(exposed));
        P=[reshape(g{1}(i),[],1) reshape(g{2}(j),[],1) reshape(g{3}(k),[],1)];
        P(:,d)=P(:,d)+s*h/2;
        offsets=zeros(4,3);
        offsets(:,sideAxes)=h/2*[-1 -1;1 -1;1 1;-1 1];
        if s<0, offsets=flipud(offsets); end
        block=block+1;
        parts{block}=repelem(P,4,1)+repmat(offsets,size(P,1),1);
    end
end
vertices=vertcat(parts{:});
faces=reshape(1:size(vertices,1),4,[])';
end

function compareGeometry(V,F,g,solid,h)
[gridVertices,gridFaces]=cellBoundary(g,solid,h);
fig=figure('Name','Geometry comparison','NumberTitle','off', ...
    'Color','w','Units','normalized','Position',[.08 .18 .84 .60]);
bounds=[min(V);max(V)]; pad=2*h;
for k=1:2
    ax(k)=subplot(1,2,k,'Parent',fig); %#ok<AGROW>
    if k==1
        patch('Parent',ax(k),'Vertices',V,'Faces',F,'FaceColor',[.30 .47 .65],'EdgeColor','none');
        title(ax(k),'Original STL');
    else
        patch('Parent',ax(k),'Vertices',gridVertices,'Faces',gridFaces, ...
            'FaceColor',[.06 .59 .52],'EdgeColor','none');
        title(ax(k),'Solid used for airflow');
    end
    daspect(ax(k),[1 1 1]);
    xlim(ax(k),bounds(:,1)'+[-pad pad]); ylim(ax(k),bounds(:,2)'+[-pad pad]);
    zlim(ax(k),bounds(:,3)'+[-pad pad]); view(ax(k),3); axis(ax(k),'vis3d');
    xlabel(ax(k),'X'); ylabel(ax(k),'Y'); zlabel(ax(k),'Z');
    light('Parent',ax(k),'Position',[1 -2 3]);
    lighting(ax(k),'flat');
end
sync=linkprop(ax,{'CameraPosition','CameraTarget','CameraUpVector','CameraViewAngle'});
setappdata(fig,'cameraSync',sync);
rotate3d(fig,'on');
end
