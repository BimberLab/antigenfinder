from antigenfinder.epitopes.runners.base import Predictor, PredictorUnavailableError, COMMON_COLUMNS
from antigenfinder.epitopes.runners.hlathena import HlathenaPredictor
from antigenfinder.epitopes.runners.mhcflurry import MhcflurryPredictor
from antigenfinder.epitopes.runners.netmhcpan import NetMhcPanPredictor

PREDICTORS: dict[str, type[Predictor]] = {
    'netmhcpan': NetMhcPanPredictor,
    'mhcflurry': MhcflurryPredictor,
    'hlathena': HlathenaPredictor,
}
