function replay_paired()
% Optional independent MATLAB replay of Table 1 without fitting the network.
% Same angular order as the code in the NSP repository. No toolboxes used.
p = fileparts(mfilename('fullpath'));
D = load(fullfile(p,'paired_model.mat'));
H = (D.centers-5)/5;
for k=1:4
    A = D.(sprintf('W%d',k));
    H = [H ones(size(H,1),1)]*A;
    if k<4, H=tanh(H); end
end
Y = 5+5*H;
y0 = readmatrix(fullfile(p,'prediction128.csv'),'NumHeaderLines',1);
assert(max(abs(reshape(Y(1,:),2,[])'-y0),[],'all')<1e-10);
T = (0:255)'*(2*pi/256);
R = readmatrix(fullfile(p,'results.csv'),'NumHeaderLines',1);
% results.csv begins with a text column. Keep only the six numerical metrics.
R = R(:,end-5:end);
measures = zeros(5,6,size(Y,1));
for i=1:size(Y,1)
    measures(:,:,i)=analyze(reshape(Y(i,:),2,[])',5);
end
A = [analyze([cos(T),sin(T)],6); measures(:,:,1); mean(measures(:,:,2:end),3)];
assert(max(abs(A-R([1:6,12:21],:)),[],'all')<1e-10);
disp('Full-grid means in Table 1 order (trigonometric, frozen, cubic)');
disp(A(:,[1 3 5]));
end

function stats = analyze(X,J)
stats = zeros(J,6);
for im=1:3
    C=X;
    for l=J:-1:1
        n=size(C,1); m=n/2;
        if im==3
            even=[0 1 6 1 0]/8; odd=[0 1 1 0]/2;
        else
            v=1;
            if im==1, v=cos(2*pi/n); end
            r=sqrt(2*(1+v)); p=1/(8*v*(1+v));
            q=(r^2+2*r+2)/(4*r^3*(r+2)^2*(r^2-2));
            e=4*v^2*q;
            even=[-q e 1-2*e+2*q e -q]; odd=[-p .5+p .5+p -p];
        end
        S=zeros(n,m);
        for j=0:m-1
            % Offsets -2 and +2 coincide for m=4. Sum both contributions.
            for t=-2:2
                k=mod(j+t,m)+1;
                S(2*j+1,k)=S(2*j+1,k)+even(t+3);
            end
            S(2*j+2,mod(j+(-1:2),m)+1)=odd;
        end
        coarse=S(1:2:end,:)\C(1:2:end,:);
        detail=C-S*coarse;
        vnorm=sqrt(sum(detail.^2,2));
        stats(l,2*im-1:2*im)=[mean(vnorm),max(vnorm)];
        C=coarse;
    end
end
end
