#if (os(macOS) || os(Linux)) && !DEBUG
    import Benchmark
    import Fourier
    import Testing

    extension Allocations {
        static var signal: [Complex.Number<Double>] {
            (0..<8).map { Complex.Number(Double($0), -Double($0)) }
        }

        @Test func `Fourier.Transform.init(count:)`() {
            Self.record("Fourier.Transform.init(count:)", expected: 11) {
                Benchmark.consume(Result { try Fourier.Transform<Double>(count: 8) })
            }
        }

        @Test func `Fourier.Transform.count`() throws {
            let transform = try Fourier.Transform<Double>(count: 8)
            Self.record("Fourier.Transform.count", expected: 0) {
                Benchmark.consume(transform.count)
            }
        }

        @Test func `Fourier.Transform.bins`() throws {
            let transform = try Fourier.Transform<Double>(count: 8)
            Self.record("Fourier.Transform.bins", expected: 0) {
                Benchmark.consume(transform.bins)
            }
        }

        @Test func `Fourier.Transform.forward(_:)`() throws {
            let transform = try Fourier.Transform<Double>(count: 8)
            let signal = Self.signal
            Self.record("Fourier.Transform.forward(_:)", expected: 1) {
                Benchmark.consume(Result { try transform.forward(signal) })
            }
        }

        @Test func `Fourier.Transform.inverse(_:)`() throws {
            let transform = try Fourier.Transform<Double>(count: 8)
            let spectrum = try transform.forward(Self.signal)
            Self.record("Fourier.Transform.inverse(_:)", expected: 3) {
                Benchmark.consume(Result { try transform.inverse(spectrum) })
            }
        }

        @Test func `Fourier.Transform.forward(real:)`() throws {
            let transform = try Fourier.Transform<Double>(count: 8)
            let signal: [Double] = [0, 1, 2, 3, 4, 5, 6, 7]
            Self.record("Fourier.Transform.forward(real:)", expected: 3) {
                Benchmark.consume(Result { try transform.forward(real: signal) })
            }
        }

        @Test func `Fourier.Transform.inverse(real:)`() throws {
            let transform = try Fourier.Transform<Double>(count: 8)
            let spectrum = try transform.forward(real: [0, 1, 2, 3, 4, 5, 6, 7])
            Self.record("Fourier.Transform.inverse(real:)", expected: 6) {
                Benchmark.consume(Result { try transform.inverse(real: spectrum) })
            }
        }

        @Test func `Fourier.Goertzel.init(frequency:)`() {
            Self.record("Fourier.Goertzel.init(frequency:)", expected: 0) {
                Benchmark.consume(Fourier.Goertzel<Double>(frequency: 0.25))
            }
        }

        @Test func `Fourier.Goertzel.power(of:)`() {
            let goertzel = Fourier.Goertzel<Double>(frequency: 0.25)
            let signal: [Double] = [0, 1, 0, -1, 0, 1, 0, -1]
            Self.record("Fourier.Goertzel.power(of:)", expected: 0) {
                Benchmark.consume(goertzel.power(of: signal))
            }
        }
    }
#endif
