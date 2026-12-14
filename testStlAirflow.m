function testStlAirflow()
% Check the unit-speed sphere solution without opening a window.
r = stlAirflow('demo',[0 10 20],[1 0 0],32,false);
assert(r.relativeResidual < 1e-7,'Solver residual is too large.');
assert(any(r.solid(:)) && any(~r.solid(:)),'Invalid solid mask.');
assert(all(isnan(r.speedRatio(r.solid))),'Unexpected interior velocity.');
assert(all(isfinite(r.speedRatio(~r.solid))),'Missing fluid velocities.');
[~,i] = min(abs(r.x));
[~,j] = min(abs(r.y));
[~,k] = min(abs(r.z));
[~,a] = min(abs(r.x-2));
[~,b] = min(abs(r.y-2));
% Analytical potential flow at two radii from the unit sphere center.
% Allow for the discrete wall, finite domain and off-axis sampling.
assert(abs(-r.u(a,j,k)-(1-r.x(a)^(-3))) < 0.05,'Axial speed check failed.');
assert(abs(-r.u(i,b,k)-(1+0.5*r.y(b)^(-3))) < 0.05,'Equatorial speed check failed.');
disp('Sphere checks passed.');
end
