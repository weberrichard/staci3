clear;

L = 1.; % length of the pipe
D = 1e-3; % diffusion coefficient

fi_0 = 1.; % left boundary condition
fi_L = 0.; % right boundary condition

nx = 100; % number of division points
x = linspace(0,L,nx); % spatial coordinate vector
dx = x(2)-x(1);

fi_steady = fi_0 + (fi_L-fi_0)*x/L; % steady solution: simple linear

% transient calculation
fi = zeros(nx,1);
fi_old = fi;

dt =.01; % time step
nt = 30000; % number of time steps to calculate
n_plot = 10; % how many times should fi(x) will be plotted

figure;
plot(x,fi_steady,'k','linewidth',2);
hold on; grid on;
xlabel("x [m]");
ylabel("fi [-]");
for i=1:nt
    fi_old = fi;

    % boundary conditions
    fi(1) = fi_0;
    fi(nx) = fi_L;

    for j=2:nx-1
        fi(j) = fi_old(j) + D*dt/dx^2 * (fi_old(j-1)-2*fi_old(j)+fi_old(j+1));
    end

    if(mod(i,nt/n_plot)==0) % plotting n_plot times
        plot(x,fi);
    end
end

legend(["steady","t="+string(linspace(nt/n_plot*dt,nt*dt,n_plot))+"s"]);

