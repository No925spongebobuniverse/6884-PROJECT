function motif_em()
% EM motif(NFKB1) learning with hg38 DNA sample windows as background.
% 1) Read NFKB1 binding sites from JASPAR (MA0105.1.sites)
% 2) Compute "true" PWM from aligned 10-bp sites
% 3) Read promoter sequences (hg38) from UCSC FASTA
% 4) Sample 30-bp windows from the promoters as background
% 5) Embed each NFKB1 site at a random position in these windows
% 6) EM to recover the motif PWM and motif positions

clear; clc;
sites_file     = 'MA0105.1.sites';     % NFKB1 binding sites
promoter_file  = 'promoters_hg38_sample200.fa';   % promoter sequences (hg38) 
alphabet   = 'ACGT';
B          = length(alphabet);
alpha_true = 0.5;   
alpha_em   = 0.5;  
maxiter    = 100;
tol        = 1e-5;

L = 30;            % length of synthetic promoter windows


%% 1. Read NFKB1 
data_sites = fastaread(sites_file);

N_sites = numel(data_sites);
W  = length(strtrim(data_sites(1).Sequence));

% encode sites 
sites = zeros(N_sites, W);   

for i = 1:N_sites
    s = upper(strtrim(data_sites(i).Sequence));

    for k = 1:W
        sites(i,k) = base_to_index(s(k));
    end
end

%% 2. true PWM 
true_pwm = pwm_sites(sites, B, alpha_true);
print_pwm(true_pwm, alphabet);
cons_true = pwm_cons(true_pwm, alphabet);
fprintf('True consensus motif: %s\n', cons_true);

%% 3. Read HG38 promoter as background 
data_prom = fastaread(promoter_file);
M = numel(data_prom);
N = N_sites;
bg_promoters = zeros(N, L); 

for i = 1:N
    while true
        idx = randi(M);
        s = upper(strtrim(data_prom(idx).Sequence));
        if length(s) >= L
            break;
        end
    end
    len = length(s);
    start = randi([1, len - L + 1]);          
    seg = s(start:start+L-1);                  

    for j = 1:L
        ch = seg(j);
        switch ch
            case 'A', bg_promoters(i,j) = 1;
            case 'C', bg_promoters(i,j) = 2;
            case 'G', bg_promoters(i,j) = 3;
            case 'T', bg_promoters(i,j) = 4;
            otherwise
                bg_promoters(i,j) = randi(4);
        end
    end
end

% q_b
counts_bg = zeros(1,B);
for b = 1:B
    counts_bg(b) = sum(bg_promoters(:) == b);
end
bg = counts_bg / sum(counts_bg);
fprintf('\nEstimated background base frequencies from hg38:\n');
fprintf('A: %.3f  C: %.3f  G: %.3f  T: %.3f\n', bg(1), bg(2), bg(3), bg(4));

log_bg = log(bg + eps);

%% 4. Embed NFKB1 sites into hg38 DNA background
promoters = bg_promoters;  
S = L - W + 1;           
pos_true = zeros(N,1);

for i = 1:N
    s = randi([1, S]);     
    pos_true(i) = s;
    promoters(i, s:s+W-1) = sites(i,:);  
end

%% 5.EM
% Initialize 
pwm = rand(W, B);
pwm = pwm ./ sum(pwm, 2);
L_old = -inf;

for it = 1:maxiter
    %  E-step 
    gamma = zeros(N, S);       
    log_pwm = log(pwm + eps);

    for i = 1:N
        x = promoters(i,:);     
        log_prob = zeros(1,S);

        for s = 1:S
            lp_motif = 0;
            for k = 1:W
                b = x(s+k-1);
                lp_motif = lp_motif + log_pwm(k, b);
            end
          
            lp_bg = 0;
            for j = 1:L
                if j < s || j > s+W-1
                    b = x(j);
                    lp_bg = lp_bg + log_bg(b);
                end
            end
            log_prob(s) = lp_motif + lp_bg;
        end

        % posterior
        maxlp   = max(log_prob);
        prob_s  = exp(log_prob - maxlp);
        prob_s  = prob_s / sum(prob_s);
        gamma(i,:) = prob_s;
    end

    % log-likelihood
    L_new = 0;
    for i = 1:N
        x = promoters(i,:);
        tmp = zeros(1,S);
        for s = 1:S
            lp = 0;
            for k = 1:W
                b = x(s+k-1);
                lp = lp + log_pwm(k,b);
            end
            for j = 1:L
                if j < s || j > s+W-1
                    b = x(j);
                    lp = lp + log_bg(b);
                end
            end
            tmp(s) = lp;
        end
        maxlp = max(tmp);
        L_new = L_new + (maxlp + log(sum(exp(tmp - maxlp))));
    end

    if abs(L_new - L_old) < tol
        fprintf('Converged at iter %d.\n', it);
        break;
    end
    L_old = L_new;

    %  M-step: 
    counts = zeros(W,B);
    for i = 1:N
        x = promoters(i,:);
        for s = 1:S
            w_s = gamma(i,s);
            for k = 1:W
                b = x(s+k-1);
                counts(k,b) = counts(k,b) + w_s;
            end
        end
    end

    pwm = counts + alpha_em;
    pwm = pwm ./ sum(pwm,2);
end

fprintf('\nEstimated motif PWM:\n');
print_pwm(pwm, alphabet);

cons_est = pwm_cons(pwm, alphabet);
fprintf('Estimated consensus motif: %s\n', cons_est);

% Accuracy
[~, pos_est] = max(gamma, [], 2);
num_correct = sum(pos_est == pos_true);
fprintf('\n start position accuracy: %d / %d (%.1f%%)\n', ...
    num_correct, N, 100 * num_correct / N);

%% 6. Plot true vs EM PWM 
figure('Name','True vs EM-estimated PWM (real DNA background)', ...
       'Position',[100 100 800 400]);

subplot(1,2,1);
imagesc(true_pwm);
colorbar;
title('True PWM');
xlabel('Base'); ylabel('Position');
set(gca,'XTick',1:B,'XTickLabel',cellstr(alphabet'));

subplot(1,2,2);
imagesc(pwm);
colorbar;
title('EM-estimated PWM');
xlabel('Base'); ylabel('Position');
set(gca,'XTick',1:B,'XTickLabel',cellstr(alphabet'));


end

%functions


function idx = base_to_index(ch)
    switch upper(ch)
        case 'A', idx = 1;
        case 'C', idx = 2;
        case 'G', idx = 3;
        case 'T', idx = 4;
        otherwise
            error('Unexpected base: %s', ch);
    end
end

function pwm = pwm_sites(sites, B, alpha)
    [N_sites, W] = size(sites);
    counts = zeros(W,B);
    for i = 1:N_sites
        for k = 1:W
            b = sites(i,k);
            counts(k,b) = counts(k,b) + 1;
        end
    end
    pwm = counts + alpha;
    pwm = pwm ./ sum(pwm,2);
end

function print_pwm(pwm, alphabet)
    [W,B] = size(pwm);
    fprintf('Pos  ');
    for b = 1:B
        fprintf('  %c    ', alphabet(b));
    end
    fprintf('\n');
    for k = 1:W
        fprintf('%2d : ', k);
        for b = 1:B
            fprintf('%0.3f ', pwm(k,b));
        end
        fprintf('\n');
    end
end

function cons = pwm_cons(pwm, alphabet)
    [W,~] = size(pwm);
    cons = repmat('N', 1, W);
    for k = 1:W
        [~, idx] = max(pwm(k,:));
        cons(k) = alphabet(idx);
    end
end

