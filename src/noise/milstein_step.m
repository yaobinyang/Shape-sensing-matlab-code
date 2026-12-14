function Z = milstein_step(Z, A, B, dW, dt)
% One step of the Milstein scheme in the form of Eq. (43), Gaussian increments dW (Mxn).
n = size(B, 3);
w = repmat(dW, 3, 1);
BY = zeros([size(Z), n]);
noise = zeros(size(Z)); second = noise;
for j = 1:n
    BY(:,:,j) = Z*B(:,:,j).';
    noise = noise + BY(:,:,j).*w(:,j);
end
for j = 1:n
    second = second + (noise.*w(:,j) - BY(:,:,j)*dt)*B(:,:,j).'/2;
end
Z = Z + Z*A.'*dt + noise + second;
end
