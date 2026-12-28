% Matrix operations, cofactor propagation and a seven-route levelling network.
% Heights in metres, route lengths in kilometres, corrections in millimetres.
% This script runs in a fresh checkout. MATLAB diary stores the unedited output.
assert(~isfolder('results'),'Use a fresh output directory.')
mkdir results
format short
format compact

%% Example 1 - Matrix construction
pageNumber = 1;
diary('results/m01.txt')
fprintf('MATLAB R%s    Example 1    Matrix construction\n',version('-release'))
echo on
D = zeros(5)
E = eye(5)
L = 1:6;
P = diag(L)
echo off
diary off
draw_result
if strcmp(getenv('GITHUB_ACTIONS'),'true')
    capture_display(pageNumber);
end

%% Example 1 - Determinant, inverse and two solutions
pageNumber = 2;
diary('results/m02.txt')
fprintf('MATLAB R%s    Example 1    Determinant, inverse and two solutions\n',version('-release'))
echo on
N = [4 0 30 -30; 0 4 29 30; 30 29 40 -1; -30 30 -1 40];
W = [15;11;30;-27];
fprintf('det(N) = %.0f\n',det(N))
Ni = inv(N);
fprintf('%13.9f%13.9f%13.9f%13.9f\n',Ni.')
X = N\W;
Xi = Ni*W;
disp('    Left division     Inverse')
fprintf('%15.9f%15.9f\n',[X Xi].')
assert(norm(N*X-W,inf)<1e-10 && norm(X-Xi,inf)<1e-10)
echo off
diary off
draw_result
if strcmp(getenv('GITHUB_ACTIONS'),'true')
    capture_display(pageNumber);
end

%% Example 1 - Matrix product and element update
pageNumber = 3;
diary('results/m03.txt')
fprintf('MATLAB R%s    Example 1    Matrix product and element update\n',version('-release'))
echo on
A = [1 0 7 -7;1 0 6 -8;1 0 7 -7;1 0 6 -8;
     0 1 8  8;0 1 8  7;0 1 7  7;0 1 7  6];
B = A*A.';
fprintf('%6d%6d%6d%6d%6d%6d%6d%6d\n',B.')
A(3,3) = 54;
A(3,:)
echo off
diary off
draw_result
if strcmp(getenv('GITHUB_ACTIONS'),'true')
    capture_display(pageNumber);
end

%% Example 1 - Covariance and cofactor propagation
pageNumber = 4;
diary('results/m04.txt')
fprintf('MATLAB R%s    Example 1    Covariance and cofactor propagation\n',version('-release'))
echo on
DLL = [9 -3 0;-3 4 -5;0 -5 16];
f = [1 3 -1];
DF = f*DLL*f.'
sigmaF = sqrt(DF);
fprintf('sigma_F = %.9f\n',sigmaF)
QLL = [3 2 -1;2 4 1;-1 1 2];
p2 = 1/QLL(2,2)
J = [1 1 -1;0 1 -2];
Qphi = J*QLL*J.'
assert(DF==73 && isequal(Qphi,[13 9;9 8]))
echo off
diary off
draw_result
if strcmp(getenv('GITHUB_ACTIONS'),'true')
    capture_display(pageNumber);
end

%% Example 2 - Closures and normal matrix
pageNumber = 5;
diary('results/m05.txt')
fprintf('MATLAB R%s    Example 2    Closures and normal matrix\n',version('-release'))
echo on
HA = 5.016; HB = 6.016;
h = [1.359;2.009;0.363;1.012;0.657;0.238;-0.595];
d = [1.1 1.7 2.3 2.7 2.4 1.4 2.6];
P = diag(1./d); Q = diag(d); r = 7-3;
A = [1 0 -1  0 0 0 0;0 1 0 -1 0 0 0;
     1 -1 0  0 1 0 0;1 0 0  0 0 1 1];
b = (HB-HA)*[1;1;0;1];
W = 1000*(A*h-b)
Naa = A*Q*A.'
Nai = inv(Naa);
fprintf('%12.8f%12.8f%12.8f%12.8f\n',Nai.')
echo off
diary off
draw_result
if strcmp(getenv('GITHUB_ACTIONS'),'true')
    capture_display(pageNumber);
end

%% Example 2 - Corrections and adjusted heights
pageNumber = 6;
diary('results/m06.txt')
fprintf('MATLAB R%s    Example 2    Corrections and adjusted heights\n',version('-release'))
echo on
K = -(Naa\W);
fprintf('K = %.7f  %.7f  %.7f  %.7f\n',K)
V = Q*A.'*K;
ha = h+V/1000;
disp('   V (mm)       h_hat (m)')
fprintf('%11.6f%15.9f\n',[V ha].')
H = [HA+ha(1);HA+ha(2);HB-ha(7)];
fprintf('C,D,E (m) = %.9f  %.9f  %.9f\n',H)
s0 = sqrt(V.'*P*V/r);
fprintf('sigma_0 = %.9f mm\n',s0)
assert(norm(A*V+W,inf)<1e-9 && norm(A*ha-b,inf)<1e-10)
echo off
diary off
draw_result
if strcmp(getenv('GITHUB_ACTIONS'),'true')
    capture_display(pageNumber);
end

%% Example 2 - Precision of CD and E
pageNumber = 7;
diary('results/m07.txt')
fprintf('MATLAB R%s    Example 2    Precision of CD and E\n',version('-release'))
echo on
Qh = Q-Q*A.'*Nai*A*Q;
fprintf('%10.6f%10.6f%10.6f%10.6f%10.6f%10.6f%10.6f\n',Qh.')
sigmaCD = s0*sqrt(Qh(5,5));
fprintf('Q_CD = %.9f   sigma_CD = %.9f mm\n',Qh(5,5),sigmaCD)
F = [1 0 0 0 0 1 0;0 0 0 0 0 0 -1];
HE = [HA;HB]+F*ha;
QE = diag(F*Qh*F.');
disp('   H_E (m)         Q_E        sigma_E (mm)')
fprintf('%13.9f%15.9f%15.9f\n',[HE QE s0*sqrt(QE)].')
assert(abs(diff(HE))<1e-10 && abs(diff(QE))<1e-10)
echo off
diary off
draw_result
if strcmp(getenv('GITHUB_ACTIONS'),'true')
    capture_display(pageNumber);
end

%% Example 3 - Design and normal equations
pageNumber = 8;
diary('results/m08.txt')
fprintf('MATLAB R%s    Example 3    Design and normal equations\n',version('-release'))
echo on
HA = 5.016; HB = 6.016;
h = [1.359;2.009;0.363;1.012;0.657;0.238;-0.595];
d = [1.1 1.7 2.3 2.7 2.4 1.4 2.6];
P = diag(1./d); r = 7-3;
X0 = [HA+h(1);HA+h(2);HB-h(7)];
B = [1 0 0;0 1 0;1 0 0;0 1 0;-1 1 0;-1 0 1;0 0 -1];
c = [-HA;-HA;-HB;-HB;0;0;HB];
L = 1000*(h-B*X0-c);
L(abs(L)<1e-9) = 0;
disp('L (mm)'); disp(L.')
N = B.'*P*B; W = B.'*P*L;
disp('                N                         W')
fprintf('%12.8f%12.8f%12.8f%15.8f\n',[N W].')
echo off
diary off
draw_result
if strcmp(getenv('GITHUB_ACTIONS'),'true')
    capture_display(pageNumber);
end

%% Example 3 - Heights and standard errors
pageNumber = 9;
diary('results/m09.txt')
fprintf('MATLAB R%s    Example 3    Heights and standard errors\n',version('-release'))
echo on
X = N\W;
X1 = X0+X/1000;
v = B*X-L;
S = sqrt(v.'*P*v/r);
Q11 = inv(N);
disp(' X0 (m)     X (mm)       X1 (m)      sigma_H (mm)')
fprintf('%7.3f%13.6f%15.9f%15.9f\n',[X0 X X1 S*sqrt(diag(Q11))].')
disp('   v (mm)       h_hat (m)')
fprintf('%11.6f%15.9f\n',[v h+v/1000].')
fprintf('sigma_0 = %.9f mm\n',S)
assert(norm(B.'*P*v,inf)<1e-9)
assert(norm(B*X1+c-h-v/1000,inf)<1e-10)
echo off
diary off
draw_result
if strcmp(getenv('GITHUB_ACTIONS'),'true')
    capture_display(pageNumber);
end

%% Example 3 - Precision of CD and DE
pageNumber = 10;
diary('results/m10.txt')
fprintf('MATLAB R%s    Example 3    Precision of CD and DE\n',version('-release'))
echo on
fprintf('%12.8f%12.8f%12.8f\n',Q11.')
Q22 = B*Q11*B.';
fprintf('%10.6f%10.6f%10.6f%10.6f%10.6f%10.6f%10.6f\n',Q22.')
fprintf('sigma_CD = %.9f mm\n',S*sqrt(Q22(5,5)))
F = [0;-1;1];
QDE = F.'*Q11*F;
fprintf('h_DE = %.9f m    Q_DE = %.9f\n',F.'*X1,QDE)
fprintf('sigma_DE = %.9f mm\n',S*sqrt(QDE))
echo off
diary off
draw_result
if strcmp(getenv('GITHUB_ACTIONS'),'true')
    capture_display(pageNumber);
end

% Verify the same observations independently from both adjustment formulations.
assert(rank(A)==4 && rank(B)==3 && norm(A*B,inf)==0)
assert(norm(H-X1,inf)<1e-10 && norm(V-v,inf)<1e-8)
assert(norm(Qh-Q22,inf)<1e-10 && abs(s0-S)<1e-9)
assert(abs(sigmaCD-S*sqrt(Q22(5,5)))<1e-9)
assert(abs(QDE-(Q11(2,2)+Q11(3,3)-2*Q11(2,3)))<1e-10)
save('results/adjustment.mat','K','V','ha','H','Qh','X1','S','Q11','Q22','QDE','QE')
disp('Both formulations agree. All numerical checks passed.')

function capture_display(k)
drawnow
pause(1)
[status,info] = system(sprintf('env -u LD_LIBRARY_PATH bash screen.sh m%02d',k));
disp(info)
assert(status==0,'The test display could not be captured.')
end
