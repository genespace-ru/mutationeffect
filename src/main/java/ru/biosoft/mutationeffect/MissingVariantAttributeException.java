package ru.biosoft.mutationeffect;

//Indicates that there is no required attribute in VariantAttributeCalculator.Result or attribute have errors.
public class MissingVariantAttributeException extends RuntimeException {

	public MissingVariantAttributeException(String attrName)
	{
		super("Missing variant attribute: " + attrName);
	}
}
