function func_F = FourierTransform(func, dt)

func_F = fftshift(func);
func_F = ifft(func_F)/dt;
func_F = fftshift(func_F);

end