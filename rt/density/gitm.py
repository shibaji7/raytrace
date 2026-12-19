import datetime as dt
import os

import numpy as np
import xarray as xr
from loguru import logger
from scipy.io import loadmat, savemat

from rt import utils


class GITM2d(object):
    def __init__(
        self,
        cfg,
        event,
    ):
        self.cfg = cfg
        self.file_name = os.path.join(
            self.cfg.density_file_location, self.cfg.density_file_name
        )
        self.event = event
        self.load_nc_dataset()
        return

    def load_nc_dataset(self):
        """
        Load netcdf4 dataset available
        """
        self.store = {}
        drop_vars = [
            "wn",
            "vn",
            "un",
            "tn",
            "denn",
            "TEC",
            "wi",
            "vi",
            "ui",
            "SigH",
            "SigP",
            "time",
        ]
        file = self.file_name
        logger.info(f"Load files -> {file}")
        ds = xr.open_dataset(file, drop_variables=drop_vars)
        self.store["time"] = [
            dt.datetime(y, m, d, h, mm)
            for y, m, d, h, mm in zip(
                ds.year.values,
                ds.month.values,
                ds.day.values,
                ds.hour.values,
                ds.minute.values,
            )
        ]
        (
            self.store["glat"],
            self.store["glon"],
            self.store["alt"],
            self.store["eden"],
        ) = (
            ds.glat.values,
            # converted to -180 : 180
            # np.mod(180 + ds.glon.values, 360) - 180,
            np.mod(360 + ds.glon.values, 360),
            ds.alt.values / 1e3,
            ds.dene.values,
        )
        logger.info(f"Shape of eden: {ds.dene}")
        ds.close()
        del ds
        return

    def fetch_dataset(
        self,
        time,
        lats,
        lons,
        alts,
        to_file=None,
        **kwrds,
    ):
        i = np.argmin([np.abs((t - time).total_seconds()) for t in self.store["time"]])
        n = len(lats)
        D = self.store["eden"][i]
        glat = self.store["glat"]
        glon = self.store["glon"]
        galt = self.store["alt"]
        out, ix = np.zeros((len(alts), n)) * np.nan, 0
        dist = kwrds.get("dist", None)
        edit_enabled = all(
            hasattr(self.cfg, key)
            for key in (
                "edit_edens_multiplier",
                "edit_edens_loc_km",
                "edit_edens_height_km",
                "edit_edens_thickness_km",
                "edit_edens_spread_km",
            )
        )

        for lat, lon in zip(lats, lons):
            lon = np.mod(360 + lon, 360)
            idx = np.argmin(np.abs(glon - lon))
            idy = np.argmin(np.abs(glat - lat))
            o = D[:, idy, idx]
            out[:, ix] = (
                utils.interpolate_by_altitude(
                    galt, alts, o, self.cfg.scale, self.cfg.kind, method="extp"
                )
                * 1e-6
            )
            out[alts < 50, ix] = 0
            ix += 1

        if edit_enabled and dist is not None:
            dist = np.asarray(dist)
            alts = np.asarray(alts)
            edit_x_index = np.abs(dist - self.cfg.edit_edens_loc_km).argmin()
            edit_z_index = np.abs(alts - self.cfg.edit_edens_height_km).argmin()
            x_mask = np.abs(dist - self.cfg.edit_edens_loc_km) <= self.cfg.edit_edens_spread_km
            z_mask = (
                np.abs(alts - self.cfg.edit_edens_height_km)
                <= self.cfg.edit_edens_thickness_km / 2.0
            )
            pre_block = out[np.ix_(z_mask, x_mask)].copy()
            out[np.ix_(z_mask, x_mask)] *= self.cfg.edit_edens_multiplier
            self.edit_edens_xlim_index = int(edit_x_index)
            self.edit_edens_height_index = int(edit_z_index)
            self.edit_edens_block_before = pre_block
            self.edit_edens_block_after = out[np.ix_(z_mask, x_mask)].copy()
            logger.info(
                f"Applied GITM edens edit at range index {self.edit_edens_xlim_index}, "
                f"height index {self.edit_edens_height_index}, "
                f"range window={int(x_mask.sum())} cols, "
                f"alt window={int(z_mask.sum())} rows, "
                f"center before={float(pre_block[pre_block.shape[0] // 2, pre_block.shape[1] // 2]):.3f}, "
                f"center after={float(out[self.edit_edens_height_index, self.edit_edens_xlim_index]):.3f}"
            )

        self.param, self.alts = out, galt
        if to_file:
            savemat(to_file, dict(ne=self.param))
        return self.param, self.alts

    def load_from_file(self, to_file: str):
        logger.info(f"Load from file {to_file.split('/')[-1]}")
        self.param = loadmat(to_file)["ne"]
        return self.param
