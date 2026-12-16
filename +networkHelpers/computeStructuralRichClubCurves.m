% Calculate normalized binary and weighted structural rich-club coefficients across degree thresholds at 25% density.
function curves = computeStructuralRichClubCurves(streamlines,pre,nrand)
% Match Structural_Analyses_2's pre/post RNG resets and 15% then 25% order.
% Reproduce the preceding draws so the 25% reference ensemble stays fixed.
state = rng;
restore = onCleanup(@() rng(state));
n = size(streamlines,3);
weights = streamlines / 75000;
observed = zeros(size(weights));
cutoffs = zeros(n,1);
for i = 1:n
    observed(:,:,i) = threshold_proportional(weights(:,:,i),0.25);
    degrees = sort(sum(observed(:,:,i)>0,2),'descend');
    cutoffs(i) = degrees(2)-1;
end
k = 1:min(cutoffs);
assert(~isempty(k),'No common rich-club degree threshold.');
curves = nan(n,numel(k),2);
for visit = [true false]
    rng(3)
    scans = find(pre == visit).';
    for i = scans
        W15 = threshold_proportional(weights(:,:,i),0.15);
        for r = 1:nrand
            randmio_und(W15,10);
        end
    end
    for i = scans
        W = observed(:,:,i);
        raw = richClubCurves(W,double(W>0),k);
        refs = nan(numel(k),2,nrand);
        for r = 1:nrand
            Wr = randmio_und(W,10);
            refs(:,:,r) = richClubCurves(Wr,double(Wr>0),k);
        end
        curves(i,:,:) = reshape(divideByReference(raw,mean(refs,3)),1,[],2);
    end
end
end

function curves = richClubCurves(W, B, k)
    curves = nan(numel(k),2);
    if isempty(k)
        return
    end
    binary = rich_club_bu(B, k(end));
    % This BCT version uses degree >= k in rich_club_wu. Shift its index to
    % match the binary rule of degree > k.
    weighted = rich_club_wu(W, k(end)+1);
    weighted = weighted(2:end);
    % When all nodes are retained, the weighted numerator and denominator
    % contain the same edges, so the coefficient is 1.
    weighted(k < min(sum(B,2))) = 1;
    curves = [binary(:), weighted(:)];
end

function normalized = divideByReference(observed, referenceMean)
normalized = nan(size(observed));
valid = isfinite(observed) & isfinite(referenceMean) & abs(referenceMean) > eps;
normalized(valid) = observed(valid) ./ referenceMean(valid);
end
