import Fourier
import Numeric
import Testing

@Suite
struct `Fourier.Cosine Tests` {
    @Test(arguments: 1...16)
    func `The forward transform is the sum that defines it`(n: Int) throws {
        let x = Self.signal(n)
        #expect(Self.distance(try Self.cosine(n).forward(x), Self.naive(x)) <= Self.tolerance)
    }

    @Test(arguments: Array(1...16) + [17, 64, 97, 100])
    func `The inverse of the forward transform is the signal`(n: Int) throws {
        let x = Self.signal(n, seed: 3)
        let transform = try Self.cosine(n)
        #expect(Self.distance(try transform.inverse(try transform.forward(x)), x) <= Self.tolerance)
    }

    @Test(arguments: 1...16)
    func `The inverse of one coefficient is its cosine`(n: Int) throws {
        let transform = try Self.cosine(n)
        for k in 0..<n {
            let spectrum = (0..<n).map { $0 == k ? 1.0 : 0 }
            let wave = (0..<n).map { Self.weight(k, $0, of: n) }
            #expect(Self.distance(try transform.inverse(spectrum), wave) <= Self.tolerance, "bin \(k)")
        }
    }

    @Test(arguments: 1...16)
    func `A constant has only its first coefficient`(n: Int) throws {
        let spectrum = try Self.cosine(n).forward([Double](repeating: 3, count: n))
        let expected = (0..<n).map { $0 == 0 ? 3 * Double(n).squareRoot() : 0 }
        #expect(Self.distance(spectrum, expected) <= Self.tolerance)
    }

    @Test(arguments: 1...16)
    func `The forward transform is the double sum that defines it`(n: Int) throws {
        let x = Self.signal(n * n)
        #expect(Self.distance(try Self.cosine(n).forward(square: x), Self.naive(square: x, of: n)) <= Self.tolerance)
    }

    @Test(arguments: 1...16)
    func `The inverse of the forward transform is the block`(n: Int) throws {
        let x = Self.signal(n * n, seed: 5)
        let transform = try Self.cosine(n)
        #expect(Self.distance(try transform.inverse(square: try transform.forward(square: x)), x) <= Self.tolerance)
    }

    @Test(arguments: 1...16)
    func `A constant block has only its first coefficient`(n: Int) throws {
        let spectrum = try Self.cosine(n).forward(square: [Double](repeating: 3, count: n * n))
        let expected = (0..<(n * n)).map { $0 == 0 ? 3 * Double(n) : 0 }
        #expect(Self.distance(spectrum, expected) <= 4 * Self.tolerance)
    }

    @Test
    func `A line is the sum that defines it, and comes back`() {
        let x = Self.signal(8, seed: 7)
        let spectrum = Fourier.Cosine<Double>.forward(InlineArray<8, Double> { x[$0] })
        let back = Fourier.Cosine<Double>.inverse(spectrum)
        #expect(Self.distance(spectrum.indices.map { spectrum[$0] }, Self.naive(x)) <= Self.tolerance)
        #expect(Self.distance(back.indices.map { back[$0] }, x) <= Self.tolerance)
    }

    @Test
    func `A block is the double sum that defines it, and comes back`() {
        let x = Self.signal(64, seed: 11)
        let spectrum = Fourier.Cosine<Double>.forward(square: InlineArray<64, Double> { x[$0] })
        let back = Fourier.Cosine<Double>.inverse(square: spectrum)
        #expect(Self.distance(spectrum.indices.map { spectrum[$0] }, Self.naive(square: x, of: 8)) <= Self.tolerance)
        #expect(Self.distance(back.indices.map { back[$0] }, x) <= Self.tolerance)
    }

    @Test
    func `A constant block has only its first coefficient, exactly`() {
        let spectrum = Fourier.Cosine<Double>.forward(square: InlineArray(repeating: 3))
        #expect(spectrum.indices.map { spectrum[$0] } == (0..<64).map { $0 == 0 ? 24 : 0 })
    }

    @Test
    func `Float works the same`() {
        let block = InlineArray<64, Float> { Float(($0 * 13) % 7) - 3 }
        let back = Fourier.Cosine<Float>.inverse(square: Fourier.Cosine<Float>.forward(square: block))
        #expect(block.indices.allSatisfy { Swift.abs(back[$0] - block[$0]) < 1e-5 })
    }

    @Test
    func `A transform of no samples fails`() {
        #expect(throws: Fourier.Error.count) { try Fourier.Cosine<Double>(count: 0) }
    }

    @Test(arguments: [6, 8])
    func `A line or block of another count fails`(n: Int) throws {
        let transform = try Self.cosine(n)
        #expect(throws: Fourier.Error.count) { try transform.forward(Self.signal(n - 1)) }
        #expect(throws: Fourier.Error.count) { try transform.inverse(Self.signal(n + 1)) }
        #expect(throws: Fourier.Error.count) { try transform.forward(square: Self.signal(n)) }
        #expect(throws: Fourier.Error.count) { try transform.inverse(square: Self.signal(n * n + 1)) }
    }
}

extension `Fourier.Cosine Tests` {
    static func weight(_ k: Int, _ t: Int, of n: Int) -> Double {
        let scale = (Double(k == 0 ? 1 : 2) / Double(n)).squareRoot()
        return scale * Double.cos(Double.pi * Double(((2 * t + 1) * k) % (4 * n)) / Double(2 * n))
    }

    static func naive(_ x: [Double]) -> [Double] {
        x.indices.map { k in x.indices.reduce(0) { $0 + x[$1] * weight(k, $1, of: x.count) } }
    }

    static func naive(square x: [Double], of n: Int) -> [Double] {
        x.indices.map { bin in
            x.indices.reduce(0) { $0 + x[$1] * weight(bin / n, $1 / n, of: n) * weight(bin % n, $1 % n, of: n) }
        }
    }

    static func signal(_ count: Int, seed: Int = 1) -> [Double] {
        (0..<count).map { Double(($0 * 7_919 + seed * 104_729) % 1_013) / 1_013 - 0.5 }
    }

    static func distance(_ x: [Double], _ y: [Double]) -> Double {
        x.count == y.count ? zip(x, y).reduce(0) { Swift.max($0, Swift.abs($1.0 - $1.1)) } : .infinity
    }

    static func cosine(_ n: Int) throws -> Fourier.Cosine<Double> {
        try Fourier.Cosine<Double>(count: Cardinal(UInt(n)))
    }

    static let tolerance = 1e-14
}
