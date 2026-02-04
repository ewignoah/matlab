%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%% IMAGE PROCESSOR %%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%% P.Vega & F.Veiga  %%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%


clc; clear all;        
%% Input Parameters
htot    = 0.4;                                      % Height (m) of the tube.
fps_rec = 500;                                      % Frame rate when recording the video.
R       = 0.006/2;                                  % Radius (m) of the sphere.
g       = 9.81;                                     % Gravity (m2/s) constant.
rho_ball= 2475;                                     % Density (kg/m3) of the sphere.

%% Choose the movies and parameters for the three trials:
% Edit filenames, t0 and rho_fluid if needed
trials = { ...
    struct('videoFile','aceite_glicerina.avi','t0',5.0,'rho_fluid',1260,'label','Glycerin'), ...
    struct('videoFile','aceite_vaselina.avi','t0',4.0,'rho_fluid',1260,'label','Vaseline'), ...
    struct('videoFile','aceite_sae_30.avi','t0',5.0,'rho_fluid',1260,'label','SAE30') ...
};

% Prepare arrays to collect results
Ntrials = numel(trials);
Re_values = zeros(1,Ntrials);
Cd_values = zeros(1,Ntrials);
labels = cell(1,Ntrials);

%% Loop over trials: read, process, compute velconst, mu, Re, Cd, and show diagnostics
for ti = 1:Ntrials

    % assign trial-specific variables
    video       = VideoReader(trials{ti}.videoFile);  % Reading the video.
    t_0         = trials{ti}.t0;                      % When (s) do we start analyzing the video?
    rho_fluid   = trials{ti}.rho_fluid;               % Density (kg/m3) of the fluid.
    labels{ti}  = trials{ti}.label;

    %% Get the main video parameters
    background  = read(video,1);                        % Getting background of the video.
    background  = squeeze(background(:,:,1,:));         % Take only the first channel.
    fps_rep     = video.FrameRate;                      % How fast is this thing playing?
    t_final     = video.Duration - t_0;                 % Duration of the movie.
    numframes   = video.NumberOfFrames;                 % Total number of frames.
    h_pixel           = video.Height;                   % Get the total number of vertical pixels.
    vertical_scale    = htot/h_pixel;                   % (m/pixel), scale to convert pixel to meters 

    %% Processing the video
    movie       = read(video,[round(t_0*fps_rep),Inf]); % Cutting the video.
    movie       = squeeze(movie(:,:,1,:));              % Take only the first channel.
    movie_sub   = background - movie;                   % Delete background.
    threshold   = graythresh(movie_sub);                % Threshold.
    bwmovie     = imbinarize(movie_sub,threshold);      % Make it binary.
    bwnumframes = round((numframes-t_0*fps_rep));       % Number of frames to analyze.

    % Show the procedure (this will update for each trial)
    figure(1);
    subplot(1,3,1); imshow(movie(:,:,10))
    title(sprintf('Original - %s', labels{ti}))
    subplot(1,3,2); imshow(movie_sub(:,:,10))
    title('Subtracted background')
    subplot(1,3,3); imshow(bwmovie(:,:,10))
    title('Binary')

    %% Tracking moving object
    centroids = zeros(bwnumframes, 2);

    for k = 1:bwnumframes
        s = regionprops(bwmovie(:,:,k), 'centroid');
        if isempty(s)
            centroids(k, :) = [NaN NaN];
        else
            centroids(k, :) = s.Centroid;
        end
    end

    % Show the tracking (this will update per trial)
    for k = 1:15:bwnumframes
        figure(2); 
        imshow(bwmovie(:,:,k)); hold on; 
        % plot only valid points to avoid NaN plotting issues
        valid_plot_idx = 1:15:k;
        valid_plot_idx = valid_plot_idx(~isnan(centroids(valid_plot_idx,1)));
        plot(centroids(valid_plot_idx, 1),centroids(valid_plot_idx, 2),'g.','MarkerSize',8)
        % Tune the video
        % Time stamp
        title( sprintf('%s - t = %0.2f s', labels{ti}, k/fps_rec ));
        hold off;
    end

    % Store the data
    % Note: keep same time vector construction as original (uses fps_rec)
    time    = (1:bwnumframes)'/fps_rec;         % time vector.
    ypos    = centroids(:,2)*vertical_scale;    % vertical position.

    % remove NaN rows before fitting
    valid_idx = ~isnan(ypos);
    time_valid = time(valid_idx);
    ypos_valid = ypos(valid_idx);

    % Adjustment to a polynomial fit (linear fit)
    pcoeff  = polyfit(time_valid,ypos_valid,1);             % polynomial coefficients.
    yposfit = polyval(pcoeff,time_valid);                   % interpolated values.

    %% Calculating the speed of the ball
    vel_all  = gradient(yposfit)/(1/fps_rec);  % velocity array for valid times
    velconst = pcoeff(1);                       % slope from linear fit (m/s)
    fprintf('Trial %d (%s): velconst = %g m/s\n', ti, labels{ti}, velconst);

    %% Computing the Stokes drag
    Fg      = (rho_ball-rho_fluid)*g*(4/3)*pi*R^3; 
    mu      = Fg/(6*pi*R*abs(velconst));

    %% Computing Re
    % Reynolds number based on sphere diameter (D = 2*R)
    Re = rho_fluid * (2*R) * abs(velconst) / mu;

    %% Computing Cd
    % At terminal velocity, drag equals the net downward force (Fg)
    A = pi * R^2;  % projected cross-sectional area of the sphere
    Cd = 2 * Fg / (rho_fluid * A * velconst^2);

    % Save trial results
    Re_values(ti) = Re;
    Cd_values(ti) = Cd;

    fprintf('Trial %d (%s): mu = %g Pa*s, Re = %g, Cd = %g\n', ti, labels{ti}, mu, Re, Cd);

    %% Playing the video (position and velocity) - per trial update
    figure(3);clf;
    subplot(1,2,1)
        plot(time_valid,ypos_valid,'g','Linewidth',3)
        ylabel('Vertical position [m]')
        xlabel('time [s]')
        hold on
        plot(time_valid,yposfit,'--k','Linewidth',2)
    %     axis([0 3.5 0 0.45])

    legend('Vertical position from video', 'Fitting curve','Location','NorthWest')
    legend box off
    set(gca , 'Fontsize',18)
    set(gca,'TickLabelInterpreter', 'latex')

    subplot(1,2,2);
        % align vel_all with time_valid for plotting
        plot(time_valid,vel_all,'m','Linewidth',3)
        ylabel('Vertical velocity [m/s]')
        xlabel('time [s]')
        axis([0 time_valid(end) velconst*0.9 velconst*1.1])
    set(gca , 'Fontsize',18)
    set(gca,'TickLabelInterpreter', 'latex')

    % pause briefly so you can see per-trial figures if running interactively
    pause(0.5);

end % end loop over trials

%% ---- Plot Cd vs Re (log–log) with Stokes & Brown–Lawler ----
figure(4); clf; hold on;

% Plot theoretical curves
Re_theory = logspace(-3, 3, 400);
Cd_stokes = 24 ./ Re_theory;
Cd_BrownLawler = 24 ./ Re_theory .* (1 + 0.15 * Re_theory.^0.687);
loglog(Re_theory, Cd_stokes, 'k--', 'LineWidth',2);
loglog(Re_theory, Cd_BrownLawler, 'b-', 'LineWidth',2);

% Plot experimental points (distinct markers/colors)
colors = {'ro','gs','md'}; % red circle, green square, magenta diamond
for ti = 1:Ntrials
    loglog(Re_values(ti), Cd_values(ti), colors{ti}(1), 'MarkerFaceColor',colors{ti}(1), 'MarkerSize',8);
    % add text label near each point, offset for clarity
    text(Re_values(ti)*1.1, Cd_values(ti)*1.1, labels{ti}, 'FontSize',12);
end

% Formatting
xlabel('Reynolds number, $Re$', 'Interpreter','latex');
ylabel('Drag coefficient, $C_D$', 'Interpreter','latex');
legend_entries = [{'Stokes formula'},{'Brown \& Lawler (2003)'} , labels];
legend(legend_entries,'Location','best');
grid on;
set(gca,'FontSize',14,'TickLabelInterpreter','latex');
title('Drag coefficient vs Reynolds number (log--log)','Interpreter','latex');
xlim([1e-3 1e3]); % optional limits; adjust if needed
hold off;