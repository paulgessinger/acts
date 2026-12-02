@defgroup vertexing Vertexing
@brief Algorithms and data structures for vertex reconstruction

@section vertexing_seeder_migration Migrating vertex seeders

Custom seeders implement Acts::IVertexSeeder. Implement `seed()` with
Acts::VertexSeedingOptions and keep per-event data in the state returned by
`makeState()`. Cached seeders use `setTracksToRemove()` to update that state
between calls. Pass a `std::shared_ptr<const Acts::IVertexSeeder>` to the
iterative or adaptive multi-vertex finder configuration.

To migrate an existing direct seeder call and preserve its reference and
impact-parameter policy, pass the relevant fields from the old finder options:

@code{.cpp}
auto state = seeder->makeState(options.magFieldContext);
Acts::VertexSeedingOptions seedOptions{
    options.geoContext, options.magFieldContext, &options.constraint,
    options.useConstraintInFit};
auto seeds = seeder->seed(tracks, seedOptions, state);
@endcode

For a new call, omit the reference to seed relative to the origin. Omitting
the impact-parameter override selects the seeder's own policy. The contexts
and any reference vertex must outlive the call.
