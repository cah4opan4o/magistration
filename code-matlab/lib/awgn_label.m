function label = awgn_label(M)
%AWGN_LABEL Происхождение кривой ber_theory.
label = 'AWGN (теория)';
if M==16, label='AWGN (Монте-Карло)'; end
end
