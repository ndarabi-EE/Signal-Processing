clc; clear; close all;

N = 512; 

% Read the original image pixel values
fid = fopen('lena.raw','r');       
img = fread(fid, [N N], 'uchar');
fclose(fid);

img = double(img');

% Display the original image
figure; 
imagesc(img,[0,255]);
colormap(gray);
axis equal;
axis off;
title('Original Image');

% Original image DFT magnitude spectrum 
F = fft2(img);
F_shifted = fftshift(F);
F_magnitude = log(1 + abs(F_shifted));

figure;
imagesc(F_magnitude);
colormap(gray);
axis equal;
axis off;
title('Original Image DFT Spectrum');

% Construct 8x8 DCT transform matrix
B = 8;       
DCT_matrix = zeros(B,B);

for k = 0:B-1
    for n = 0:B-1

        if k == 0
            alpha = 1/sqrt(B);
        else
            alpha = sqrt(2/B);
        end
        
        DCT_matrix(k+1,n+1) = alpha*cos(((2*n+1)*k*pi)/(2*B));
    end
end 

% Coefficients set to zero
percent_zero = [50 75 90 95];

keep_rows = [4 4 2 2];
keep_cols = [8 4 3 2];

for num = 1:4

    reconstructed_img = zeros(N,N);

    % get the number of rows and columns to keep
    rows_to_keep = keep_rows(num);
    cols_to_keep = keep_cols(num);

    mask = zeros(B,B);
    % keep only the low frequency coefficients
    mask(1:rows_to_keep,1:cols_to_keep) = 1;  

    for row = 1:B:N
        for col = 1:B:N

            % take one 8x8 block from the image
            block = img(row:row+B-1, col:col+B-1);

            % find the DCT of this block
            DCT_block = DCT_matrix * block * DCT_matrix';

            % removes high frequency coefficients 
            DCT_block = DCT_block .* mask;

            % quantize the remaining DCT coefficients using 8 bits
            min_value = min(min(DCT_block));
            max_value = max(max(DCT_block));

            delta = (max_value - min_value) / 255;

            if delta ~= 0
                quantized_block = round((DCT_block - min_value)/ delta);
                DCT_block = quantized_block * delta + min_value;
            end 

            % reconstruct the block using inverse DCT
            reconstructed_block = DCT_matrix' * DCT_block * DCT_matrix;

            reconstructed_img(row:row+B-1,col:col+B-1) = reconstructed_block;
        end 
    end 
    
    % compute the number of coefficients were kept
    kept_coeff = rows_to_keep * cols_to_keep;

    % compute the number of 8x8 blocks
    number_of_blocks = (N/B) * (N/B);

    total_bits = number_of_blocks * kept_coeff * 8;

    % compute bits per pixel
    bits_per_pixel = total_bits / (N * N);

    % compute MSE
    MSE = mean(mean((img - reconstructed_img).^2));
    
    % compute PSNR
    PSNR = 10*log10((255)^2/MSE);

    % display the results 
    fprintf('*** %d%% coefficients set to zero ***\n',percent_zero(num));
    fprintf('Total bits: %d\n', total_bits);
    fprintf('Bits per pixel: %.2f\n', bits_per_pixel);
    fprintf('PSNR: %.2f dB\n', PSNR);

    % Plots reconstructed images
    figure;
    imagesc(reconstructed_img,[0,255]);
    colormap(gray);
    axis equal;
    axis off;
    title(['Reconstructed Image: ', num2str(percent_zero(num)), '% Coefficients Set to Zero']);
   
    % compute DFT magnitude spectrum of reconstructed image
    F = fft2(reconstructed_img);
    F_shifted = fftshift(F);
    magnitude_spectrum = log(1 + abs(F_shifted));

    figure;
    imagesc(magnitude_spectrum);
    colormap(gray);
    axis equal;
    axis off;
    title(['DFT Spectrum: ', num2str(percent_zero(num)), '% Coefficients Set to Zero']);

end

   
    








