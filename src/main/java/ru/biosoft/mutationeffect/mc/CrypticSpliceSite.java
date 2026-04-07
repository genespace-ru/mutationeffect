package ru.biosoft.mutationeffect.mc;

import java.nio.charset.StandardCharsets;

import javax.json.Json;
import javax.json.JsonObject;
import javax.json.JsonObjectBuilder;
import javax.json.JsonValue;

import ru.biosoft.mutationeffect.JSONSerializable;
import ru.biosoft.mutationeffect.calculators.DisruptedSpliceSiteCalc.DisruptedSpliceSite;
import ru.biosoft.mutationeffect.data.Interval;

public class CrypticSpliceSite implements JSONSerializable
{
	Interval motifLocation;//on alt chromosome (or rc(alt chromosome))
	byte[] motif;
	double maxentscore;
	
	DisruptedSpliceSite dss;
	
	@Override
	public JsonValue toJSON() {
		JsonObjectBuilder builder = Json.createObjectBuilder();
		//builder.add("pos", pos);
		builder.add("motif", new String(motif, StandardCharsets.UTF_8));
		builder.add("maxentScore", maxentscore);
		return builder.build();
	}
	@Override
	public void fromJSON(JsonValue json) {
		JsonObject obj = json.asJsonObject();
		//pos = obj.getInt("pos");
		motif = obj.getString("context").getBytes(StandardCharsets.UTF_8);
		maxentscore = obj.getJsonNumber("maxentScore").doubleValue();
	}
}