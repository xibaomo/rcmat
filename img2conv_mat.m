function [eps_conv,inv_eps_conv] = img2conv_mat(eps_img,max_order)
nx = size(eps_img,1);
ny = size(eps_img,2);
F_eps_raw = fft2(eps_img);
F_eps_coeffs = F_eps_raw/(nx*ny);

inv_eps_img = 1./eps_img;
F_inv_eps = fft2(inv_eps_img);
F_inv_eps_coeffs = F_inv_eps/(nx*ny);

F_eps_shifted = fftshift(F_eps_coeffs);
F_inv_eps_shifted = fftshift(F_inv_eps_coeffs);
kx_fft_range = [-2*max_order:2*max_order];
ky_fft_range = [-2*max_order:2*max_order];
cx = floor(nx/2)+1;
cy = floor(ny/2)+1;

start_kx_idx = cx + kx_fft_range(1);
end_kx_idx = cx + kx_fft_range(end);
start_ky_idx = cy + ky_fft_range(1);
end_ky_idx = cy + ky_fft_range(end);

F_eps_truncated = F_eps_shifted(start_kx_idx:end_kx_idx,start_ky_idx:end_ky_idx);
F_inv_eps_truncated=F_inv_eps_shifted(start_kx_idx:end_kx_idx,start_ky_idx:end_ky_idx);

orders_x = 2*max_order+1;
orders_y = 2*max_order+1;
total_orders = orders_x*orders_y;
eps_conv = zeros(total_orders,total_orders);
inv_eps_conv = zeros(total_orders,total_orders);

for m_lin_idx = 1:total_orders
    kx_out = floor((m_lin_idx-1)/orders_y) - max_order;
    ky_out = mod(m_lin_idx-1,orders_y) - max_order;
    for p_lin_idx = 1:total_orders
        kx_in = floor((p_lin_idx-1)/orders_y) - max_order;
        ky_in = mod(p_lin_idx-1,orders_y) - max_order;
        
        kx_diff = kx_out - kx_in;
        ky_diff = ky_out - ky_in;
        
        idx_kx_diff = kx_diff - kx_fft_range(1) + 1;
        idx_ky_diff = ky_diff - ky_fft_range(1) + 1;
        eps_conv(m_lin_idx,p_lin_idx) = F_eps_truncated(idx_kx_diff,idx_ky_diff);
        inv_eps_conv(m_lin_idx,p_lin_idx) = F_inv_eps_truncated(idx_kx_diff,idx_ky_diff);
    end
end


