function c = psk16()
% PSK16  Unit-energy 16-PSK constellation & Gray mapping
%
%   c = psk16() returns a struct with:
%     c.M        : 16 (constellation size)
%     c.k        : 16x1 phase indices (0..15), phase = 2*pi*k/16
%     c.sym      : 16x1 complex unit-energy symbols exp(1j*2*pi*k/16)
%     c.bits     : 16x4 Gray-coded bits (MSB -> LSB) for each phase index k
%     c.gray_dec : 16x1 decimal value of Gray bits (0..15)
%     c.bin2idx  : 16x1 lookup table: bin2idx(dec + 1) -> 1-based index in c.sym

    c.M = 16;
    c.k = (0:15).';
    c.sym = exp(1j * 2 * pi * c.k / 16);

    % Standard binary-reflected Gray code (matches PDF p.1 counterclockwise from +I)
    % k=0: 0000, k=1: 0001, k=2: 0011, k=3: 0010, k=4: 0110, ...
    c.gray_dec = bitxor(c.k, bitshift(c.k, -1));

    % 16x4 bit matrix (MSB first)
    c.bits = zeros(16, 4);
    for b = 1:4
        c.bits(:, b) = bitget(c.gray_dec, 5 - b);
    end

    % Inverse lookup: 4-bit decimal (0..15) -> 1-based symbol index (1..16)
    c.bin2idx = zeros(16, 1);
    for idx = 1:16
        c.bin2idx(c.gray_dec(idx) + 1) = idx;
    end
end
