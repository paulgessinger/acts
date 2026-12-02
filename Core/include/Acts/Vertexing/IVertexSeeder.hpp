// This file is part of the ACTS project.
//
// Copyright (C) 2016 CERN for the benefit of the ACTS project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#pragma once

#include "Acts/Geometry/GeometryContext.hpp"
#include "Acts/MagneticField/MagneticFieldContext.hpp"
#include "Acts/Utilities/Any.hpp"
#include "Acts/Utilities/Result.hpp"
#include "Acts/Vertexing/Vertex.hpp"

#include <optional>
#include <vector>

namespace Acts {

/// Borrowed inputs for one synchronous seeding call.
struct VertexSeedingOptions {
  /// Geometry context for track positions and propagation.
  const GeometryContext& geoContext;
  /// Magnetic field context for propagation.
  const MagneticFieldContext& magFieldContext;
  /// Optional reference position and covariance for seed finding.
  const Vertex* reference = nullptr;
  /// Override whether to calculate impact parameters relative to the reference.
  /// Without an override the seeder uses its own policy.
  std::optional<bool> useReferenceForImpactParameters = std::nullopt;

  /// @return The reference, or an origin vertex with zero covariance.
  const Vertex& referenceOrOrigin() const;
};

/// Produces candidate vertices from tracks and an optional seeding reference.
class IVertexSeeder {
 public:
  /// Type-erased state owned by the caller and reusable across seeding calls.
  using State = AnyBase<128>;

  /// Virtual destructor.
  virtual ~IVertexSeeder() = default;

  /// @param tracks Input track collection.
  /// @param options Seeding contexts, reference and impact parameter policy.
  /// @param state State created by this seeder's makeState().
  /// @return Ordered seed candidates, possibly empty, or a seeding error.
  virtual Result<std::vector<Vertex>> seed(
      const std::vector<InputTrack>& tracks,
      const VertexSeedingOptions& options, State& state) const = 0;

  /// Create seeding state for the given magnetic field context.
  virtual State makeState(const MagneticFieldContext& mctx) const = 0;

  /// Mark tracks for removal from the seeder's cached track collection.
  virtual void setTracksToRemove(
      State& state, const std::vector<InputTrack>& removedTracks) const = 0;
};

}  // namespace Acts
