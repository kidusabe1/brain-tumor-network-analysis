% Perform a two-sided permutation test of the difference between two independent group means.
function p = permutationTest(A, B, ...
numberOfPermutations)
    rng(3) % same random numbers every time
    differences = zeros(numberOfPermutations, 1);
    n = numel(A);
    m = numel(B);
    values = [A(:); B(:)];
    for i = 1:numberOfPermutations
        I = randperm(n + m);
        differences(i) = mean(values(I(1:n))) - ...
        mean(values(I(n+1:end)));
    end
    originalDifference = abs(mean(A) - ...
    mean(B));
    count = sum(abs(differences) >= ...
    originalDifference);
    p = (count + 1)/(numberOfPermutations + 1);
end
