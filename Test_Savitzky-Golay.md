\documentclass{article}
\usepackage[a4paper, total={6in, 10in}]{geometry} 

\usepackage{braket}
\usepackage{amsmath}

\title{DSP.525.627 Digital Signal Processing \\ Final Project: Savitzky Golay Filter} 

\author{Prepared by Gizem Karslioglu}
\date{1 November 2023}

\begin{document}

\maketitle
\textbf{Approach of the Project} 
There is a 15-seconds recording of waves with noises  such as wind, and bird sounds. Savitzky-Golay (S-G) filter  will be implemented on this audio signal in .mp3 format.Then, alternative filtering methods will be discussed for a comparison of S-G filter effectiveness.   \\
\vspace{5mm}

\maketitle
\textbf{Introduction} 
One of the problem in signal processing is eliminating the noise from a noisy measured signal and extracting the desired signal.\\\\

Assume a signal is defined as\\

\vspace{5mm}
\centering\begin{math} x(n)=s(n) + v(n) \end{math} \\
\vspace{5mm}
where \begin{math} x(n) \end{math} is a noisy measured original signal, \begin{math} s(n)  \end{math} is desired signal and \begin{math} v(n) \end{math} is undesired noise component. \\

We design a filter to remove noise component \begin{math} v(n) \end{math} and to extract desired signal \begin{math} s(n) \end{math} from original signal \begin{math} x(n) \end{math}. \\

Output signal \begin{math} y(n) \end{math} can be written as\\
\vspace{5mm}
\centering\begin{math} y(n)=y_s(n) + y_v(n) \end{math} \\
\vspace{5mm}
where \begin{math} y_s(n) \end{math} is the output of input signal
\begin{math} s(n) \end{math} and \begin{math} y_v(n) \end{math} is the output due to undesired noise component \begin{math} v(n) \end{math}.\\

In ideal condition, we expect the desired signal and noise component in frequency domain expressed:\\

\vspace{5mm}
\centering\begin{math} Y_s(\omega)=H(\omega)S(\omega) = S(\omega) \end{math}\\
\vspace{5mm}
\centering\begin{math} Y_v(\omega)=H(\omega)V(\omega) = 0 \end{math}\\
\vspace{5mm}
where \begin{math} H(\omega) \end{math}  is frequency response,  \begin{math} S(\omega) \end{math} is desired signal in frequency domain and \begin{math} V(\omega) \end{math} is corresponding noise component in frequency domain. On the other hand, it isn't always possible to see \begin{math} V(\omega)=0 \end{math}. We expect to see some noises from a signal so that we apply filter to reduce noises from the measured signal. 
The filter doesn't affect the desired signal however some noise will remain after filter is applied. \\

Noise reduction by a filter can be calculated using Noise Reduction Ratio (NRR).\\

\vspace{5mm}
\centering \begin{math} NRR= \frac{\sigma_y_v^2}{\sigma_v^2} = \int_{-\pi}^{\pi} |H(\omega)|^2 \frac{d\omega}{2\pi} = \sum_{n} h_n^2  \end{math} \\ 
\vspace{5mm}
\centering Since \begin{math} H(\omega) \end{math} is the frequency response of an ideal low-pass filter, frequency will range between minus and plus cut-off frequency \begin{math} -\omega_cutoff \leq \omega \leg \omega_cutoff \end{math}. NRR can for an ideal low-pass filter be expressed as \\

\vspace{5mm} %5mm vertical space

\centering \begin{math} NRR= \frac{\sigma_y_v^2}{\sigma_v^2} = \int_{-\omega_c}^{\omega_c} 1 . \frac{d\omega}{2 \pi}  = \frac{1 \omega_c}{2\pi} = \frac{\omega_c}{\pi}  \end{math} \\
\vspace{5mm} %5mm vertical space

NRR is the proportion of the signal bandwidth with respect to Nyquist interval \begin{math} *^1 \end{math}. This conclusion is valid for low, mid and high frequency signals. The noise reduction can be formulated with Signal to Noise Ratio (SNR):\\

SNR for input and output of filters can be stated in terms of mean-square error (mse): \\
\vspace{5mm} %5mm vertical space

\begin{math} SNR_{in}=\frac{E[s(n)^2]}{E[v(n)^2]}  \end{math}\\
\vspace{5mm} %5mm vertical space
\begin{math} SNR_{out}=\frac{E[y_s(n)^2]}{E[y_v(n)^2]}  \end{math}\\
\vspace{5mm} %5mm vertical space

and the relation between SNR and NRR:\\
\vspace{5mm} %5mm vertical space

\begin{math} \frac{SNR_{out}}{SNR_{in}} = \frac{1}{NRR}  \end{math}\\
\vspace{5mm}
This means that maximizing the Signal-to-Noise Ratio is the minimizing the Noise-Reduction-Ratio. \\

There are two design issues that are transient response of the filter and amount of delay. If the filter has a linear phase, and the magnitude of frequency response equals 1.\\

\begin{math} |H(\omega)| =1  \end{math} \\
\vspace{5mm}
There are various FIR filtering methods reducing noises such as Comb and Notch filters, well-known FIR filter designs such as Butterworth, Chebyshev, and Elliptic methods, and simple average method. Known FIR filter designs attenuate high-frequency noise while preserving the low frequency components of the signal  \begin{math} x(n) \end{math}. Signal averaging method is equivalent with FIR Comb filter. Signal averaging is not efficient as IIR Comb because the signal averaging requires  \begin{math} N-1 \end{math} multiple delays \begin{math}  z^{-D} \end{math} but IIR Comb requires 1 delay. For signal averaging method, the higher N value brings higher density of zeros along Nyquist interval; the narrower the signal harmonic peaks and the more the filter surpressess the noise \begin{math} *^1 \end{math}.  \\
\vspace{5mm}
One of the FIR noise reduction filter is Savitzky-Golay (S-G) smoothing filter. S-G filters are used to smooth data based on local least-squares polynomial approximation \begin{math} *^2 \end{math}. It  has linear phase and it is applicable for higher N values. S-G filter is used for high degree of noise reduction and it is useful preserving  high frequencies of desired signals   \begin{math} s(n) \end{math}. \\
\vspace{5mm}
Most common applications are processing Electrocardiogram (ECG) data, Ultrasound imaging, Synthetic Aperture Radar (SAR) data and Hyperspectral imaging.\\
\vspace{5mm}
S-G is applied to the noisy signal \begin{math} x(n) \end{math} and noise \begin{math} v(n) \end{math} is smoothed until an unacceptable degree. The S-G filter is also known as polynomial smoothing or least-square smoothing filters.\\  




\vspace{10mm} %10mm vertical space


\maketitle
\textbf{Local Least-Squares Polynomial Approximation} \\
\vspace{5mm}

The method that Savitzky-Golay proposed was smoothing the data based on Local Least-Squares Polynomial Approximation.
The idea is first fitting the polynomial to a set of 'Input Samples' and then evaluating the resulting polynomial at a 'Single Point'. The advantage of the Least-Squares smoothing is the reducing the measured noise while preserving the 'Shape' and 'Height' of waveform peaks. In here, the waveform peaks is defined as Gaussian shaped peaks.\\

The goal is minimizing the mean-squared approximation error for the group of input samples centered on \begin{math} n=0 \end{math}

Assume that \begin{math} x(n) \end{math} is a sequence of samples of a signal, and there are \begin{math} 2M+1 \end{math} samples centered at \begin{math} n=0 \end{math}.\\
\vspace{5mm}
We can define the coefficients of a polynomial as\\
\vspace{5mm}
\centering \begin{math}  p(n) = \sum_{k=0}^{N}(a_k n^k) \end{math}\\
\vspace{5mm}
There are multiple steps to apply least-squares smoothing to a signal \begin{math} x(n) \end{math}:\\ 
\vspace{5mm}
1.Defining Approximation Error

Assume \begin{math} \epsilon_N \end{math} is the Mean squared approximation error.\\
\vspace{5mm}
\centering \begin{math} \epsilon_N = \sum_{n=-M}^{M}(p(n) - x[n])^2 \end{math}\\ 
\vspace{5mm}
\centering \begin{math} \epsilon_N = \sum_{-M}^{M}(\sum_{k=0}^{N}(a_k n^k - x[n])^2)  \end{math}\\
\vspace{5mm}
where \begin{math} M \end{math} is the half-width of the approximation interval.\\ 
\vspace{5mm}
Then, we can write \begin{math} 0^th \end{math} order polynomial coefficient:\\ 
\vspace{5mm}
\begin{math} y[0]=p(0)=a_0 \end{math} \\
\vspace{5mm}
where \begin{math} a_0 \end{math} is the coefficient of the \begin{math} 0^th \end{math} order polynomial.\\
\vspace{5mm}
2. Shifting Analysis Interval\\
\vspace{5mm}
We establish an interval with a certain number of samples that is \begin{math} 2M+1 \end{math}.  After polynomial fitting completed for the first set of samples, it's moved to the next block of samples ( \begin{math} 2M+1 \end{math}). This is a shifting the analysis interval from left to right by each sample set. \\
\vspace{5mm}
We define the next origin and the next middle sample of the block (new \begin{math} 2M +1\end{math} sample set) is positioned on center.Then, polynomial fitting and evaluation of the central location is being repeated.\\
\vspace{5mm}
3. Finding a Single-Finite Duration Impulse Response equivalent to Least-Squares Polynomial Smoothing for ALL shifts of \begin{math} 2M +1\end{math} sample interval\\
\vspace{5mm}
3.1 Determining the optimal coefficients of the polynomial\\
We differentiate approximation error, equal the differentiation to Zero, and then we calculate the optimal coefficients of the polynomial:\\

\centering \begin{math} p(n) =\sum_{k=0}^{N} a_k n^k \end{math} \\
\vspace{5mm}

\centering \begin{math}  \frac{\partial \epsilon_N}{\partial a_i} = \sum_{n=-M}^{M}(2 n^i (\sum_{k=0}^{N}(a_k n^k - x[n])^2))  \end{math}\\
\vspace{5mm}

There are \begin{math} N+1 \end{math} unknown coefficients \begin{math} (a_k) \end{math} \\
\vspace{5mm}
Then, we can organize \begin{math} N+1 \end{math} unknowns:\\
\vspace{5mm}
\begin{math}  \sum_{k=0}^{N}(\sum_{n=-M}^{M} (n^{i+k}) a_k ) = \sum_{n=-M}^{M} n^i x[n] \end{math}\\
\vspace{5mm}
where \begin{math} i = 0,1,2,...,N\end{math}\\
\vspace{5mm}
This is the normal equations for the the Least-Square Approximation. \\
\vspace{5mm}
There are some requirements for order \begin{math} (N) \end{math} and center of interval length \begin{math} (M) \end{math}:\\

\vspace{5mm}
i. If \begin{math} M \end{math} and \begin{math} N \end{math} are too large, the polynomial is not good.\\
\vspace{5mm}
ii. If \begin{math} N \end{math} is too close to \begin{math} 2M \end{math} , the polynomial is not also good.\\
\vspace{5mm}
iii. If \begin{math} N = 2M  \end{math} , the polynomial fits to the  \begin{math} 2M+1  \end{math} data samples so that there is no smoothing result.\\
\vspace{5mm}

\vspace{10mm}
\maketitle
\textbf{The characterization of S-G Filter} \\
\vspace{5mm}
1. S-G filters minimize NRR but coefficients of impulse response adding the contstraints.\\
\vspace{5mm}
2. Frequency response \begin{math} H(\omega) \end{math} shows a flatness at stop-band.\\ 
\vspace{5mm}
3. It's possible to fit a certain number of points to different degree polynomials. \\
\vspace{5mm}
Before Designing a Savitzky-Golay Filter, we need to define some vector parameters:\\

\vspace{10mm} %10mm vertical space

\maketitle
\textbf{Vector Basis} \\

\vspace{5mm}
\centering \begin{math} \widehat{x} =c_0 \end{math}  (Constant Polynomial) \\
\vspace{5mm}
\centering \begin{math} \widehat{x} =c_0+c_1 m  \end{math} (Linear Polynomial)\\
\vspace{5mm}
\centering \begin{math} \widehat{x} =c_0+c_1 m + c_2 m^2 \end{math} (Quadratic Polynomial)\\
\vspace{5mm}
\centering \begin{math} \widehat{x} =c_0+c_1 m + c_2 m^2 + c_3 m^3\end{math} (Qubic Polynomial)\\
\vspace{5mm}
We determine optimal polynomial coefficients  \begin{math} c_i \end{math} that fit the best to curve plotted over the data.  \begin{math} c_i \end{math} can be estimated using with least-square fitting. It minimizes the Mean Square Error (mse). \\
\vspace{5mm}
Assume that we implement quadratic polynomial. We can write fitting error  \begin{math} e_m \end{math} as \\
\vspace{5mm}
\centering \begin{math} e_m = x_m - \widehat{x_m} - (c_0 + c_1 m + c_2 m) \end{math} \\
 

















\begin{math}  \end{math}
.\\
.\\
.\\

\begin{figure}[h!] \centering 
\includegraphics[scale=0.45]{RMO}    %Comando para agregar la imagen
\caption{Pie de imagen: Imagen con extensión PDF}  %Agregar pie de texto
\label{Fig:Rectificador}         %Etiqueta de la imagen           
\end{figure}  

\begin{figure}[h!] \centering
\includegraphics[scale=0.05]{BUTTON}
\caption{Pie de imagen: Fotografía con extensión  JPG}
\label{Fig:PushButton}
\end{figure}  


\begin{math} *^1 = Orfanidis \end{math} \\
\begin{math} *^2 = Schafer \end{math} \\
\end{document}
