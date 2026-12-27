extension Fourier.Cosine {
    @inlinable
    public static func forward(_ signal: InlineArray<8, Scalar>) -> InlineArray<8, Scalar> {
        let eighth: Scalar = 0.125
        let scale = eighth.squareRoot()
        var spectrum = analysis(signal)
        for place in spectrum.indices { spectrum[place] *= scale }
        return spectrum
    }

    @inlinable
    public static func inverse(_ spectrum: InlineArray<8, Scalar>) -> InlineArray<8, Scalar> {
        let eighth: Scalar = 0.125
        let scale = eighth.squareRoot()
        var signal = synthesis(spectrum)
        for place in signal.indices { signal[place] *= scale }
        return signal
    }

    @inlinable
    public static func forward(square block: InlineArray<64, Scalar>) -> InlineArray<64, Scalar> {
        eighth(of: turned(turned(block, by: analysis), by: analysis))
    }

    @inlinable
    public static func inverse(square spectrum: InlineArray<64, Scalar>) -> InlineArray<64, Scalar> {
        eighth(of: turned(turned(spectrum, by: synthesis), by: synthesis))
    }
}

extension Fourier.Cosine {
    @inlinable
    internal static func eighth(of block: InlineArray<64, Scalar>) -> InlineArray<64, Scalar> {
        InlineArray { block[$0] * 0.125 }
    }

    @inlinable
    internal static func turned(
        _ block: InlineArray<64, Scalar>,
        by transform: (InlineArray<8, Scalar>) -> InlineArray<8, Scalar>
    ) -> InlineArray<64, Scalar> {
        var result = block
        for row in 0..<8 {
            let first = 8 * row
            let line = transform([
                block[first], block[first + 1], block[first + 2], block[first + 3],
                block[first + 4], block[first + 5], block[first + 6], block[first + 7],
            ])
            for column in 0..<8 { result[8 * column + row] = line[column] }
        }
        return result
    }

    @inlinable
    internal static func analysis(_ signal: InlineArray<8, Scalar>) -> InlineArray<8, Scalar> {
        let outer = signal[0] + signal[7]
        let second = signal[1] + signal[6]
        let third = signal[2] + signal[5]
        let inner = signal[3] + signal[4]
        let even = Self.even(outer - inner, second - third)
        let odd = Self.odd(signal[3] - signal[4], signal[2] - signal[5], signal[1] - signal[6], signal[0] - signal[7])
        let ends = outer + inner
        let middle = second + third
        return [ends + middle, odd[3], even[0], odd[2], ends - middle, odd[1], even[1], odd[0]]
    }

    @inlinable
    internal static func synthesis(_ spectrum: InlineArray<8, Scalar>) -> InlineArray<8, Scalar> {
        let even = Self.even(spectrum[2], spectrum[6])
        let odd = Self.odd(spectrum[7], spectrum[5], spectrum[3], spectrum[1])
        let sum = spectrum[0] + spectrum[4]
        let difference = spectrum[0] - spectrum[4]
        let outer = sum + even[0]
        let second = difference + even[1]
        let third = difference - even[1]
        let inner = sum - even[0]
        return [
            outer + odd[3], second + odd[2], third + odd[1], inner + odd[0],
            inner - odd[0], third - odd[1], second - odd[2], outer - odd[3],
        ]
    }

    @inlinable
    internal static func even(_ first: Scalar, _ second: Scalar) -> InlineArray<2, Scalar> {
        let shared = (first + second) * 0.541196100146196984399723
        return [shared + first * 0.765366864730179543456920, shared - second * 1.847759065022573512256366]
    }

    @inlinable
    internal static func odd(_ a: Scalar, _ b: Scalar, _ c: Scalar, _ d: Scalar) -> InlineArray<4, Scalar> {
        let shared = (a + b + c + d) * 1.175875602419358716974467
        let outer = (a + d) * 0.899976223136415704638510
        let inner = (b + c) * 2.562915447741506178796086
        let first = shared - (a + c) * 1.961570560806460898252364
        let second = shared - (b + d) * 0.390180644032256535696570
        return [
            a * 0.298631336201370424094788 - outer + first,
            b * 2.053119868637347009854146 - inner + second,
            c * 3.072711026845665347738026 - inner + first,
            d * 1.501321110071460985182231 - outer + second,
        ]
    }
}
