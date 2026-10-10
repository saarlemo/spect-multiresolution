clear;clc

visualizationDir = fileparts(mfilename("fullpath"));
f1 = plotMultiRes(0,1);
f2 = plotMultiRes(1,0);
f3 = plotMultiRes(1,1);

f1.Position = [300 300 600 600];
f2.Position = [300 300 600 600];
f3.Position = [300 300 600 600];

exportgraphics(f1, fullfile(visualizationDir, "MultiResTr.pdf"))
exportgraphics(f2, fullfile(visualizationDir, "MultiResAx.pdf"))
exportgraphics(f3, fullfile(visualizationDir, "MultiResTrAx.pdf"))


%% Aux functions
function drawCube(origin, sz, alphaVal, faceColor)
    % origin = [x y z]
    % sz = [width depth height]
    % faceColor = [R G B]
    [x, y, z] = ndgrid([0 1]);
    verts = [x(:), y(:), z(:)];
    verts = verts .* sz + origin;
    faces = [...
        1 3 7 5;
        2 4 8 6;
        1 2 6 5;
        3 4 8 7;
        1 2 4 3;
        5 6 8 7];
    patch('Vertices', verts, 'Faces', faces, ...
        'FaceColor', faceColor, ...
        'FaceAlpha', alphaVal, ...
        'EdgeColor', 'k');
end

function f = plotMultiRes(ax, tr)
    % Create figure
    f = figure;
    hold on;
    axis equal;
    view(3); % 3D view
    grid off;
    axis off;
    axis tight;
    set(gca, 'LooseInset', [0 0 0 0]); % remove white border
    % set(gca, 'Position', [0 0 1 1], 'Units', 'normalized');
    
    % Middle volume
    middlePos = [0 0 0]; % x, y, z of corner
    middleSize = [3 3 3];
    drawCube(middlePos, middleSize, 1, [0.4 0.2 0.6]);
    
    if ax && ~tr
        frontPos = [0 -1 0];
        frontSize = [3 1 3];
        backPos = [0 3 0];
        backSize = [3 2 3];
    else
        frontPos = [-2 -1 -1];
        frontSize = [6 1 6];
        backPos = [-2 3 -1];
        backSize = [6 2 6];
    end

    if ax
        % Front + back volumes
        drawCube(frontPos, frontSize, 0.2, [0.7 0.7 0.7]);
        drawCube(backPos, backSize, 0.2, [0.7 0.7 0.7])
    end

    if tr
        % Left + right volumes
        leftPos = [-2 0 0]; % left side
        leftSize = [2 3 3];
        drawCube(leftPos, leftSize, 0.8, [1 1 0.7]);
        rightPos = [3 0 0]; % right side
        rightSize = [1 3 3];
        drawCube(rightPos, rightSize, 1, [1 1 0.7]);
        
        % Up + bottom volumes
        downPos = [-2 0 -1];
        downSize = [6 3 1];
        drawCube(downPos, downSize, 1, [0 1 1]);
        upPos = [-2 0 3];
        upSize = [6 3 2];
        drawCube(upPos, upSize, 0.8, [0 1 1]);
    end

    xlim([-2 4]);
    ylim([-1 5]);
    zlim([-1 5]);

    camtarget([1 2 2]);
    campos([9 10 8]);
    camup([0 0 1]);
    camva(40);
    camproj('orthographic');
end
