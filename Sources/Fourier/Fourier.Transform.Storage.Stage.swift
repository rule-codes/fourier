extension Fourier.Transform.Storage {
    @usableFromInline
    internal struct Stage: Sendable {
        @usableFromInline
        internal let radix: Int

        @usableFromInline
        internal let span: Int

        @usableFromInline
        internal let step: Int

        @usableFromInline
        internal let turn: Int

        @usableFromInline
        internal init(radix: Int, span: Int, step: Int) {
            self.radix = radix
            self.span = span
            self.step = step
            self.turn = step &* span
        }
    }
}
