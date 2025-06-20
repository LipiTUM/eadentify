from typing import Tuple

import matplotlib.pyplot as plt
import numpy as np
import plotly.graph_objects as go

from eadentify.spectrum import Spectrum


def plot_spectrum_plotly(
    spectrum, as_centroid=True, normalize=True, label_top_peaks=False, **kwargs
):
    if normalize:
        intensity = spectrum.intensity
        intensity = intensity / intensity.max()
        yrange = [0, 1.1]
    else:
        intensity = spectrum.intensity
        yrange = [0, intensity.max() * 1.1]

    if as_centroid:
        fig = go.Figure(
            data=[
                go.Bar(
                    x=spectrum.mz,
                    y=intensity,
                    **kwargs,
                )
            ]
        )
    else:
        fig = go.Figure(
            data=[
                go.Scatter(
                    x=spectrum.mz,
                    y=intensity,
                    mode="lines",
                    **kwargs,
                )
            ]
        )
    fig.update_layout(
        xaxis=dict(
            title="m/z",
            linecolor="black",
            showgrid=False,
            zeroline=False,
        ),
        yaxis=dict(
            title="Relative Intensity" if normalize else "Intensity",
            linecolor="black", 
            showgrid=False,  
            zeroline=False,  
        ),
        plot_bgcolor="white",  
        font=dict(size=20),
        xaxis_range=[spectrum.mz.min() - 5, spectrum.mz.max() + 5],
        yaxis_range=yrange,
        autosize=True,
        width=1000,
        height=600,
    )
    if label_top_peaks:
        top_mz = []
        top_int = []

        idx = np.argmax(intensity)
        top_int.append(intensity[idx])
        top_mz.append(spectrum.mz[idx])

        mask = spectrum.mz < spectrum.precursor - 8
        mz = spectrum.mz[mask]
        intensity = intensity[mask]

        top_indices = np.argsort(intensity)[-5:]
        top_mz.extend(mz[top_indices])
        top_int.extend(intensity[top_indices])

        for m, i in zip(top_mz, top_int):
            fig.add_annotation(
                x=m,
                y=i,
                text=str(round(m, 4)),
                showarrow=False,
                yshift=10,
                font=dict(
                    size=12,
                ),
            )

    return fig


def plot_spectrum(
    mz,
    intensity,
    expected_mz=None,
    ax=None,
    **kwargs,
):

    plt.rcParams["font.size"] = 20
    if ax is None:
        _, ax = plt.subplots(figsize=(16, 9))

    ax.bar(mz, intensity, color="black", **kwargs)
    if expected_mz is not None:
        ax.vlines(expected_mz, 0, -intensity.max() * 0.3, color="red", linestyle="-")
        ax.set_ylim(-10, intensity.max() * 1.1)

    ax.set_xlabel("m/z")
    ax.set_ylabel("Intensity")
    return ax
