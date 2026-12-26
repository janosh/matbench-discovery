import { is_d3_interpolate_name, type D3InterpolateName } from 'matterviz/colors'
import type { UrlParamEntry } from 'svelte-widgets/browser'

// color_scale param: valid d3 interpolate names, defaulting to Viridis
export const url_color_scale = {
  default: `interpolateViridis` as D3InterpolateName,
  read: (params: URLSearchParams): D3InterpolateName => {
    const value = params.get(`color_scale`) ?? ``
    return is_d3_interpolate_name(value) ? value : url_color_scale.default
  },
  entry: (value: D3InterpolateName): UrlParamEntry => [
    `color_scale`,
    value,
    url_color_scale.default,
  ],
}
