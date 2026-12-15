clc
clear all
close all

% L = 20e3;
% filename = 'mask_BPA_ISMIP_HOM_A_20_heart.nc';

L = 80e3;
filename = 'mask_BPA_ISMIP_HOM_A_80_heart.nc';

%% Create mask

grid.x = (-L*3:L/80:L*3)';
grid.y = grid.x;

nx = length( grid.x);
ny = length( grid.y);

m = zeros( nx,ny);

f = 0.75;

for i = 1: nx
  for j = 1: ny
    
    x = grid.x( i);
    y = grid.y( j);
    
    %% Diamond
    
    % Southwest
    if x <= 0 && y <= 0
      if y+x > -L*f
        m( i,j) = 1;
      end
    end
    
    % Southeast
    if x >= 0 && y <= 0
      if y-x > -L*f
        m( i,j) = 1;
      end
    end
    
    % Northwest
    if x <= 0 && y >= 0
      if x-y > -L*f
        m( i,j) = 1;
      end
    end
    
    % Northeast
    if x >= 0 && y >= 0
      if y+x < L*f
        m( i,j) = 1;
      end
    end
    
    %% Semicircles
    
    % Northwest
    c = [-1,1] * L/2 * f;
    r = L*sqrt(2)/2;
    d = norm( [x,y] - c);
    if d < r*f
      m( i,j) = 1;
    end
    
    % Northeast
    c = [1,1] * L/2 * f;
    r = L*sqrt(2)/2;
    d = norm( [x,y] - c);
    if d < r*f
      m( i,j) = 1;
    end
    
  end
end

imagesc3( m);

%% Write to NetCDF

% Set up template
f = ncinfo('results_ISMIP_HOM_A_20_DIVA/main_output_ANT_grid.nc');

f.Dimensions = f.Dimensions( [1,2]); % x,y

f.Dimensions( 1).Length = nx;
f.Dimensions( 2).Length = ny;

f.Variables = f.Variables( [1,2,3]); % x,y,lon
% x
f.Variables( 1).Dimensions = f.Dimensions( 1);
f.Variables( 1).Size = nx;
% y
f.Variables( 2).Dimensions = f.Dimensions( 2);
f.Variables( 2).Size = ny;
% m
f.Variables( 3).Dimensions = f.Dimensions( [1,2]);
f.Variables( 3).Size = [nx,ny];
f.Variables( 3).Name = 'mask_BPA';
f.Variables( 3).Datatype = 'int32';
f.Variables( 3).FillValue = -9999;

% Create file
if exist( filename,'file')
  delete( filename)
end
ncwriteschema( filename, f);

ncwrite( filename,'x',grid.x);
ncwrite( filename,'y',grid.y);
ncwrite( filename,'mask_BPA',m);