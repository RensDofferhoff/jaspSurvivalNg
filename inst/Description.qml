import QtQuick
import JASP.Module

Description
{
	name:			"jaspSurvivalNg"
	title:			qsTr("Survival (NeoR)")
	description:	qsTr("Perform survival, lifetime, and recurrent-event analyses.")
	icon:			"survival-analysis.svg"
	hasWrappers:	false

	GroupTitle
	{
		title:	qsTr("Classical")
		icon:	"survival-analysis.svg"
	}

	Analysis
	{
		menu:			qsTr("Non-Parametric")
		title:			qsTr("Non-Parametric Survival Analysis")
		func:			"NonParametricSurvivalAnalysis"
	}

	Analysis
	{
		menu:			qsTr("Semi-Parametric")
		title:			qsTr("Semi-Parametric Survival Analysis")
		func:			"SemiParametricSurvivalAnalysis"
	}

	Analysis
	{
		menu:			qsTr("Parametric")
		title:			qsTr("Parametric Survival Analysis")
		func:			"ParametricSurvivalAnalysis"
		datasetInputs: [
			{ name: "data",           label: qsTr("Primary dataset"),    allColumns: true },
			{ name: "predictionData", label: qsTr("Prediction dataset"), allColumns: true, optional: true }
		]
	}

	Analysis
	{
		menu:			qsTr("Parametric Mixture")
		title:			qsTr("Parametric Mixture Survival Analysis")
		func:			"ParametricMixtureSurvivalAnalysis"
		datasetInputs: [
			{ name: "data",           label: qsTr("Primary dataset"),    allColumns: true },
			{ name: "predictionData", label: qsTr("Prediction dataset"), allColumns: true, optional: true }
		]
	}

	Analysis
	{
		menu:			qsTr("Recurrent Events")
		title:			qsTr("Recurrent Event Analysis")
		func:			"RecurrentEventAnalysis"
	}
}
