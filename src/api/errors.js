// A geometry or parameter set the solver classes reject. `messages` holds the
// validation text, one entry per problem.
export class InvalidGeometryError extends Error {
    constructor(message) {
        super(message);
        this.name = 'InvalidGeometryError';
        this.messages = String(message).split('\n').map(s => s.replace(/^\s*-\s*/, '').trim())
            .filter(s => s && !/^Parameter validation failed:?$/.test(s));
    }
}
