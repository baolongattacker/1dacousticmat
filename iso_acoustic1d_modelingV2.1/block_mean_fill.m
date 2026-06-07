function out = block_mean_fill(data, block)
    if nargin < 2
        block = 10; 
    end

    n = length(data);
    remainder = mod(n, block);

    if remainder ~= 0
        data = [data(:); zeros(block - remainder, 1)];
    else
        data = data(:);
    end

    n_new = length(data);
    out = zeros(n_new,1);

    for i = 1:block:n_new
        segment = data(i:i+block-1);
        m = mean(segment);
        out(i:i+block-1) = m;
    end
end